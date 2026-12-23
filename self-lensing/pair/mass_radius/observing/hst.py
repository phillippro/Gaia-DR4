"""HST secondary-eclipse observing design. Conditional on being able to schedule a visit."""

from functools import lru_cache
import numpy as np, pandas as pd
from scipy.special import ndtr
from scipy.optimize import brentq
from windows import out, base, models

# exposures, integration s, separation s, additional variance per exposure,
# Poisson background counts/frame. 6.5 min guide-star acquisition and first
# exposure overhead are placed before these science trains.
SETUP = {
    "F150LP": (15, 120.0, 156.0, 0.0, 0.04 * 120),
    "F225W": (8, 150.0, 288.0, 45 * 3.2**2, 45 * (20 + 0.01 * 150)),
}
RAD = [0.91, 1.54]
TAGS = ["native", "inflated"]
PLAN = {1: [-58.5], 2: [-109.0, -13.0], 3: [-96.0, 0.0, 96.0]}
N = 20000
S = np.geomspace(0.001, 0.31, 125)
rng = np.random.default_rng(251223)


@lru_cache(None)
def data(tag, fixed=False):
    x = pd.read_csv(models / (tag + ".csv.gz"))
    y = pd.read_csv(
        base / "instrument" / (("fixed_" if fixed else "") + tag + ".csv.gz")
    )
    assert (len(x) == len(y)) and np.all(np.arange(len(y)) == y["index"])
    return pd.concat([x, y], axis=1)


@lru_cache(None)
def use(tag, mode):
    d = data(tag, mode == "fixedR")
    if mode == "fixedR":
        r = RAD[TAGS.index(tag)]
        # Retain the geometry, temperatures and UV partition compatible with the
        # specified radius. Grid is re-evaluated at R_fixed in instrument/.
        w = np.exp(-0.5 * ((d.R_earth.values - r) / 0.018) ** 2)
        p = (np.arange(1200) + 0.5) / 1200
        d = d.iloc[np.searchsorted(np.cumsum(w) / w.sum(), p)].reset_index(drop=True)
    return d


def limits(a, b, sigma, k):
    # Single-sided exclusion regions under the Gaussian mixture of the wrong
    # model. Critical values for 5-sigma are parametric, not trial counts.
    alpha = ndtr(-k)
    hi = brentq(
        lambda x: np.mean(ndtr((b - x) / sigma)) - alpha,
        b.min() - 9 * sigma,
        b.max() + 9 * sigma,
    )
    lo = brentq(
        lambda x: np.mean(ndtr((x - a) / sigma)) - alpha,
        a.min() - 9 * sigma,
        a.max() + 9 * sigma,
    )
    return hi, lo


def power(a, b, sigma, k):
    hi, lo = limits(a, b, sigma, k)
    return min(np.mean(ndtr((a - hi) / sigma)), np.mean(ndtr((lo - b) / sigma)))


def precision(a, b, k):
    if power(a, b, 1e-4, k) < 0.95:
        return np.nan
    return brentq(lambda s: power(a, b, s, k) - 0.95, 1.0e-4, 1.0)


def vector(band, mode):
    return [use(tag, mode)[band + "_depth"].to_numpy() for tag in TAGS]


def theoretical():
    rows = []
    for band in SETUP:
        for mode in [
            "fixedR",
            "posterior",
            "fixed_depth",
            "co25",
            "co50",
            "co75",
            "co100",
            "uv_slope",
        ]:
            a, b = vector(
                band, mode if mode in ("fixedR", "posterior") else "posterior"
            )
            if mode.startswith("co"):
                eta = float(mode[2:]) * 0.01
                a, b = [
                    (d[band + "_WD"] + eta * d[band + "_extra"]).values
                    / d[band + "_total"].values
                    for d in map(data, TAGS)
                ]
            if mode == "uv_slope":
                a, b = [
                    np.concatenate(
                        [
                            d[band + suffix].values
                            for suffix in ("_depth_s-3", "_depth", "_depth_s3")
                        ]
                    )
                    for d in map(data, TAGS)
                ]
            if mode == "fixed_depth":
                a, b = [np.array([np.median(z)]) for z in vector(band, "fixedR")]
            rows.append(
                dict(
                    band=band,
                    mode=mode,
                    compact16=np.quantile(a, 0.16),
                    compact50=np.median(a),
                    compact84=np.quantile(a, 0.84),
                    large16=np.quantile(b, 0.16),
                    large50=np.median(b),
                    large84=np.quantile(b, 0.84),
                    gap=np.mean(a) - np.mean(b),
                    sigma95_3=precision(a, b, 3) if np.mean(a) > np.mean(b) else np.nan,
                    sigma95_5=precision(a, b, 5) if np.mean(a) > np.mean(b) else np.nan,
                    P3_at02=power(a, b, 0.02, 3) if np.mean(a) > np.mean(b) else np.nan,
                    P5_at02=power(a, b, 0.02, 5) if np.mean(a) > np.mean(b) else np.nan,
                )
            )
    return pd.DataFrame(rows)


@lru_cache(None)
def crit(band, mode, k):
    a, b = vector(band, mode)
    return np.array([limits(a, b, s, k) for s in S]).T


def overlap(times, exp, shift, half, inside):
    # Trapezoid only for edge guard slips. Contact times include R2 and b_occ.
    dur = half - inside
    w = np.zeros_like(times)
    for t in np.linspace(-0.45, 0.45, 10):
        w += (
            np.clip(
                (half[:, None] - np.abs(times + exp * t / 60 - shift[:, None]))
                / dur[:, None],
                0,
                1,
            )
            / 10
        )
    return w


def one(band, mode, tag, n, phase, floor):
    ne, exp, step, readvar, bkg = SETUP[band]
    d = use(tag, mode)
    back = pd.read_csv(out / "back.csv").query("priority=='preferred'")
    c = back.iloc[rng.integers(len(back), size=N)]
    f = d.iloc[rng.integers(len(d), size=N)]
    shift = (f.occ.values + c.cycle.values * f.P.values - c.btjd_tdb.values) * 1440
    rr = (
        RAD[TAGS.index(tag)] * 6371 / 695700 if mode == "fixedR" else f.R2.values
    ) / f.R1.values
    b, tau = f.b_occ.values, f.tau_occ.values * 1440
    outer = tau * np.sqrt((1 + rr) ** 2 - b * b)
    inner = tau * np.sqrt((1 - rr) ** 2 - b * b)
    delta = rng.uniform(-phase, phase, N)
    t = (
        np.asarray(PLAN[n])[:, None] + (np.arange(ne) - (ne - 1) / 2) * step / 60
    ).ravel()
    times = t + delta[:, None]
    # Predicted time selection only. Reject uncertain ingress/egress and allow
    # for the finite exposure. Bad frames count against the design power.
    valid = rng.random(times.shape) > 0.02
    inside = valid & (abs(times) + exp / 120 <= 45)
    outside = valid & (abs(times) - exp / 120 >= 72)
    ni = inside.sum(1)
    no = outside.sum(1)
    good = (ni >= 2) & (no >= 2)
    w = overlap(times, exp, shift, outer, inner)
    src = f[band + "_total"].values * exp
    eclipse = f[band + "_depth"].values
    norm = src[:, None] * (1 - w * eclipse[:, None])
    g = rng.normal(0, floor, (N, n))
    # Orbit-wise *additive* flux error as fraction of the full flux. This
    # includes imperfect removal of backgrounds and stellar variability.
    obs = (
        rng.poisson(norm + bkg) - bkg + rng.normal(0, np.sqrt(readvar), times.shape)
    ) / src[:, None] + np.repeat(g, ne, axis=1)
    wi = inside / np.maximum(ni, 1)[:, None]
    wo = outside / np.maximum(no, 1)[:, None]
    ext = np.sum(obs * wo, axis=1)
    y = 1 - np.sum(obs * wi, axis=1) / np.maximum(0.2, ext)
    # Conservative depth error: both in and out count noise taken outside
    # eclipse, retaining full additive orbit floors in the quadrature sum.
    v = (src + readvar + bkg) / src**2
    ivar = wi.reshape(N, n, ne).sum(2) ** 2 + wo.reshape(N, n, ne).sum(2) ** 2
    sig = np.sqrt(
        v * (1 / np.maximum(ni, 1) + 1 / np.maximum(no, 1)) + floor**2 * ivar.sum(1)
    )
    a, b = vector(band, mode)
    truth = tag == TAGS[0]

    def correct(threshold):
        return (y > threshold) if truth else (y < threshold)

    mid = (np.mean(a) + np.mean(b)) / 2
    rec = dict(
        band=band,
        model=tag,
        mode=mode,
        orbits=n,
        offset_range_min=phase,
        orbit_floor=floor,
        n=N,
        usable=good.mean(),
        in_frames=np.median(ni),
        out_frames=np.median(no),
        sigma_depth=np.median(sig[good]) if good.any() else np.nan,
        shot_frame=np.median(np.sqrt(v)),
        classification=np.mean(good & correct(mid)),
        emp_rms=np.std((y - eclipse)[good]) if good.any() else np.nan,
        bracketed=np.mean(
            good
            & ((outside & (times < 0)).sum(1) >= 2)
            & ((outside & (times > 0)).sum(1) >= 2)
        ),
    )
    for k in [3, 5]:
        threshold = np.interp(sig, S, crit(band, mode, k)[0 if truth else 1])
        rec[f"power{k}"] = np.mean(good & correct(threshold) & (sig <= S[-1]))
    return rec


def run():
    pred = theoretical()
    pred.to_csv(out / "hst_precision.csv", index=False, float_format="%.9g")
    print(
        pred[["band", "mode", "compact50", "large50", "sigma95_3", "sigma95_5"]]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    results = []
    for band in SETUP:
        for mode in ["fixedR", "posterior"]:
            for n in (1, 2, 3):
                for ph, floor in [
                    (12, 0.01),
                    (48, 0.01),
                    (12, 0.03),
                    (12, 0.05),
                    (12, 0.10),
                    (12, 0.005),
                ]:
                    for tag in TAGS:
                        results.append(one(band, mode, tag, n, ph, floor))
    d = pd.DataFrame(results)
    d.to_csv(out / "hst_trials.csv", index=False, float_format="%.9g")
    agg = (
        d.groupby(["band", "mode", "orbits", "offset_range_min", "orbit_floor"])
        .agg(
            usable=("usable", "min"),
            bracketed=("bracketed", "min"),
            sigma_depth=("sigma_depth", "max"),
            classification=("classification", "min"),
            p3=("power3", "min"),
            p5=("power5", "min"),
        )
        .reset_index()
    )
    agg.to_csv(out / "hst_power.csv", index=False, float_format="%.9g")
    print(
        agg.query("orbit_floor==.01 & mode=='posterior'")
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
