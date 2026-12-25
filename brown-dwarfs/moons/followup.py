"""Diagnostics of observed peaks. These reuse discovery data, not new detections."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar

from catalog import table
from epochs import YEAR, blocks, design, select
from physical import clipped, reflex
from search import Scan, angular, dark_mass, null_design, score, tail, wave
from survey import NOISE, draw

WIDE = "6212595980924278144"
EB = "6212595980928732032"
A16, B16 = "5809399363316632064", "5809399363316630912"
A17, B17 = "4364185165038935040", "4364185160742355200"
DENIS, GJ = "6616442994033876480", "4996141155411984128"
A91, B91 = "579379032258351488", "579379032258066432"


def local(s, p, span=0.36):
    f = 1.0 / p
    opt = minimize_scalar(
        lambda t: -s.fixed(1 / t)["gain"],
        bounds=(f - span / s.span, f + span / s.span),
        method="bounded",
        options={"xatol": 1e-11},
    )
    if not opt.success:
        raise ArithmeticError("Local peak did not converge")
    return s.fixed(1 / opt.x)


def matched(d, other):
    """Short-baseline differential check. Offsets are fitted in their local frames."""
    use, ref = [], []
    for i, r in d.iterrows():
        good = ((other.day - r.day).abs() < 60 / 86400) & (other.u * r.u + other.v * r.v > 0.999999)
        if good.sum() > 1:
            raise ValueError("Ambiguous matched transit")
        if good.any():
            use.append(i)
            ref.append(other.index[good][0])
    if len(set(ref)) != len(ref):
        raise ValueError("Repeated reference transit")
    return d.loc[use].reset_index(drop=True), other.loc[ref].reset_index(drop=True)


def differential(d, a, ref_orbit=None):
    """Subtract matched local AL measurements, allowing independent colour terms."""
    data, ref = matched(d, a)
    diff = data.copy()
    diff["y"] -= ref.y
    diff["sigma"] = np.hypot(data.sigma, ref.sigma)
    x = np.column_stack([design(diff), ref.colour])
    # Same-field comparison at nearly equal angles. A small change in the
    # scan direction times reference-frame motion is removed using its fit.
    if ref_orbit is not None:
        x = np.column_stack([x, wave(ref, *ref_orbit)])
    mu = np.linalg.lstsq(null_design(a, 2, ref_orbit), a.y, rcond=None)[0]
    diff["y"] += (design(ref)[:, :7] - design(data)[:, :7]) @ mu[:7]
    return diff, x


def fit_once(d, p, x=None):
    return Scan(d, design(d) if x is None else x, build=False).fixed(p)


def blocked_prediction(d, p, different=False):
    """Hold phase and frequency fixed. Estimate orbit in the other data.

    For each deleted time block refit sky and perturbation on the remainder.
    The held-out prediction includes astrometric nuisance terms. The period
    was selected using all data, so these contrasts are diagnostic only.
    """
    t = d.day.to_numpy()
    group = np.floor(2010 + t / YEAR) if different else blocks(t)
    z = d.y.to_numpy() / d.sigma.to_numpy()
    x = design(d) / d.sigma.to_numpy()[:, None]
    w = wave(d, p) / d.sigma.to_numpy()[:, None]
    out = []
    for k in np.unique(group):
        train = group != k
        if train.sum() <= x.shape[1] + 4:
            continue
        errors = []
        for matrix in (x, np.column_stack([x, w])):
            beta = np.linalg.lstsq(matrix[train], z[train], rcond=None)[0]
            resid = z[~train] - matrix[~train] @ beta
            errors.append(resid @ resid)
        out.append(
            dict(
                group=int(k),
                day0=t[~train].min(),
                held=int((~train).sum()),
                null_test=errors[0],
                orbit_test=errors[1],
                gain=errors[0] - errors[1],
                trained_alpha=angular(beta[-4:])[0],
            )
        )
    return out


def cap_best(d, x, mass, parallax, low=1.0, high=300.0, oversample=5):
    s = Scan(d, x, low=low, high=high, oversample=oversample)
    bound = reflex(s.period, min(13.0, mass * 0.3), mass, parallax)
    gain = clipped(s.gain, s.alpha, bound)
    k = gain.argmax()
    return dict(
        best_day=s.period[k],
        best_capped_score=score(gain[k] / s.chi, s.df0),
        median_e=np.median(s.sigma),
        rms_null=s.rms,
    )


def test_peak(d, ref, target, trial, out, ref_orbit=None):
    mass, parallax = target.mass_for_sim_mj, target.parallax_mas
    s = Scan(d, design(d))
    long = local(s, trial)
    period = long["day"]
    coeff = np.array([long[c] for c in ("cos_E", "sin_E", "cos_N", "sin_N")])
    minor = np.linalg.svd(coeff.reshape(2, 2), compute_uv=False)[1]
    sin_i = np.sqrt(1 - (minor / long["alpha_mas"]) ** 2)
    long["rv_kms"] = (
        sin_i * long["alpha_mas"] / parallax * 2 * np.pi * 149597870.7 / (period * 86400)
    )
    long["dark_mj"] = dark_mass(period, long["alpha_mas"], mass, parallax)
    long["original_grid_day"] = trial
    long["name"] = target["name"]
    long["source_id"] = sid = target.source_id
    long["scan_fap_note"] = (
        "see constrained.csv" if sid in (WIDE, B91) else "see amplitude_screen.csv"
    )
    joint, x = differential(d, ref, ref_orbit)
    xref = null_design(ref, 2, ref_orbit)
    theta = np.arctan2(d.u, d.v)
    harmonic = design(d, harmonics=True)
    extra = np.column_stack([harmonic, np.sin(5 * theta), np.cos(5 * theta)])
    worst = np.argmax(np.abs(s.z / np.sqrt(1 - s.h)))
    worst_group = blocks(s.t)
    smallest = d.loc[worst_group != worst_group[worst]]
    half = d.day < 0.5 * (d.day.min() + d.day.max())
    tofit = [
        ("baseline", d, design(d)),
        ("linear motion", d, design(d, 1)),
        ("cubic motion", d, design(d, 3)),
        ("scan harmonic 3", d, harmonic),
        ("scan harmonic 3 and offset", d, np.column_stack([harmonic, np.ones(len(d))])),
        ("scan harmonics 3 and 5", d, extra),
        ("no colour", d, design(d, colour=False)),
        ("equal weights", d.assign(sigma=np.full(len(d), d.sigma.median())), design(d)),
        ("without largest standardized block", smallest, design(smallest)),
        ("reference component", ref, xref),
        ("matched difference", joint, x),
        ("early", d.loc[half], design(d.loc[half])),
        ("late", d.loc[~half], design(d.loc[~half])),
    ]
    for year in np.unique(np.floor(2010 + d.day / YEAR).astype(int)):
        selected = d[np.floor(2010 + d.day / YEAR) != year]
        tofit.append((f"without {year}", selected, design(selected)))
    for label, data, matrix in tofit:
        if len(data) <= matrix.shape[1] + 5:
            continue
        r = fit_once(data, period, matrix)
        rank = (
            {}
            if label in ("reference component", "early", "late")
            else cap_best(data, matrix, mass, parallax)
        )
        out["variants"].append(
            dict(name=target["name"], source_id=sid, variant=label, n=len(data), **r, **rank)
        )
    for yearly in (True, False):
        cv = blocked_prediction(d, period, yearly)
        col = "year" if yearly else "block"
        out["cv"].extend(dict(name=target["name"], source_id=sid, split=col, **r) for r in cv)
        long[col + "_test_gain"] = sum(r["gain"] for r in cv)
    high = s.refine(s.stat.argmax())["day"]
    if abs(1 / high - 1 / period) < 1 / s.span:
        high = s.refine(s.peaks(2)[1])["day"]
    for hour in (0, 1):
        column = "sum" if hour else "difference"
        long["window_" + column] = abs(
            np.exp(2j * np.pi * s.t * (1 / high + (1 if hour else -1) / period)).mean()
        )
    for q in (period, high):
        z = s.fixed(q)
        when = "slow" if q == period else "fast"
        long[when + "_reference_score"] = fit_once(ref, q, xref)["score"]
        long[when + "_differential_score"] = fit_once(joint, q, x)["score"]
        alt = wave(d, high if when == "slow" else period)
        both = fit_once(d, q, np.column_stack([design(d), alt]))
        long[when + "_gain_given_other"] = both["gain"]
        long[when + "_gain"] = z["gain"]
        long[when + "_day"] = q
    out["details"].append(long)


def check_peaks(meta, samples, shared, catalog, visits, out, draws=9999):
    outdata = {k: [] for k in ("variants", "details", "cv")}
    shortlist = table(out, "constrained").set_index("source_id")
    broad = table(out, "amplitude_screen").set_index("source_id")
    for sid, ref in [(WIDE, EB), (B91, A91), (B16, A16), (A17, B17)]:
        t = meta.loc[meta.source_id == sid].iloc[0]
        listing = shortlist if sid in shortlist.index else broad
        test_peak(
            samples[sid][0],
            samples[ref][0],
            t,
            listing.loc[sid, "grid_day"],
            outdata,
            samples[ref][2],
        )
    for name, data in outdata.items():
        pd.DataFrame(data).to_csv(out / f"followup_{name}.csv", index=False, float_format="%.10g")
    compare_orbits(meta, samples, shared, catalog, visits, out, draws)


def eccentric_refit(d, order, orbit):
    """Local variable projection, starting from the archive solution.

    Free P, e and T0, solving for four Thiele-Innes coefficients and sky at
    every step. The window bounds guide local diagnostic fits only.
    """
    s = Scan(d, design(d, order), build=False)
    y = d.y.to_numpy() / s.sigma
    p, ecc, tp = orbit

    def residual(v):
        a = wave(d, v[0], v[1], v[2]) / s.sigma[:, None]
        b = np.column_stack([s.w, a])
        return y - b @ np.linalg.lstsq(b, y, rcond=None)[0]

    fit = least_squares(
        residual,
        [p, ecc, tp],
        x_scale=[p * 0.01, 0.1, p * 0.05],
        bounds=([0.75 * p, 0.0, tp - p / 2], [1.25 * p, 0.90, tp + p / 2]),
        ftol=1e-10,
        xtol=1e-11,
        max_nfev=300,
    )
    if not fit.success:
        raise RuntimeError("Local Keplerian fit failed")
    a = s.fixed(*fit.x)
    return dict(
        refit_period_d=fit.x[0],
        refit_ecc=fit.x[1],
        refit_tp=fit.x[2],
        refit_a_mas=a["alpha_mas"],
        refit_plx=a["parallax_fit"],
        refit_rms_mas=a["rms_mas"],
        on_bound=bool(fit.active_mask.any()),
    )


def compare_orbits(meta, samples, shared, catalog, visits, out, draws):
    rows, wide = [], []
    for sid, o in catalog.iterrows():
        t = meta.loc[meta.source_id == sid]
        if t.empty:
            continue
        t = t.iloc[0]
        long = o.period > 300
        orbit = o.period, o.eccentricity, o.t_periastron
        order = 1 if long else 3 if "Jerk" in o.solution_type else 2
        d = (
            samples[sid][0]
            if sid in samples
            else select(visits.loc[visits.source_id == sid], order)[0]
        )
        if len(d) < 20:
            continue
        before = Scan(d, design(d))
        after = Scan(d, null_design(d, order, orbit))
        p = before.refine(before.stat.argmax())
        z = after.refine(after.stat.argmax())
        sky = Scan(d, design(d, order), build=False)
        fit = sky.fixed(*orbit)
        r = dict(
            source_id=sid,
            name=t["name"],
            in_survey=sid in samples,
            period_d=o.period,
            ecc=o.eccentricity,
            tp=o.t_periastron,
            sky_order=order,
            archive_mas=o.semi_major_axis,
            fixed_mas=fit["alpha_mas"],
            rms_sky=sky.rms,
            rms_catalog=fit["rms_mas"],
            plx=fit["parallax_fit"],
            before_peak=p["day"],
            before_grid_score=p["grid_score"],
            after_at_before=after.fixed(p["day"])["score"],
            after_peak=z["day"],
            after_grid_score=z["grid_score"],
            **eccentric_refit(d, order, orbit),
        )
        if not long and sid in samples:
            # Conditional residual search, not independent confirmation.
            for kind in NOISE:
                raw = draw(after, sid, shared[sid], kind, draws, stage=33)
                r[kind + "_residual_fap"] = tail(after.maxima(raw), z["grid_score"])
        rows.append(r)
        print(
            "Catalog",
            t["name"],
            round(o.period, 4),
            round(fit["alpha_mas"], 3),
            "mas, residual peak",
            round(z["day"], 5),
            flush=True,
        )
        if sid == GJ:
            # The older 4.10 yr is a preliminary imaging scale. Do not
            # identify a harmonic without a resolved orbit through this epoch.
            a = Scan(d, design(d, 1), high=2000.0)
            best = a.refine(a.stat.argmax())
            for tag, trial in [
                ("blind circular 1-2000 d", (best["day"], 0.0, 0.0)),
                ("Gaia shape", orbit),
                ("Gaia period circular", (o.period, 0.0, 0.0)),
                ("preliminary imaging circular", (4.1 * YEAR, 0.0, 0.0)),
                ("half preliminary circular", (2.05 * YEAR, 0.0, 0.0)),
            ]:
                wide.append(dict(source_id=sid, test=tag, **a.fixed(*trial)))
    pd.DataFrame(rows).to_csv(out / "catalog_checks.csv", index=False, float_format="%.10g")
    pd.DataFrame(wide).to_csv(out / "gj1001_checks.csv", index=False, float_format="%.10g")
