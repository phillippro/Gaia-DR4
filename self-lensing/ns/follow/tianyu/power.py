"""Conditional Tianyu time-series simulations for TIC 119830871. No observed Tianyu data."""

import argparse, sys
from pathlib import Path
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.special import ndtr, ndtri

HERE = Path(__file__).resolve().parent
SEED = 200671
NN = 20000
NI = 16000
FAP = 0.01
FRAC = 0.90
DAYS = 1440
CYCLES = [347, 350]
RED_SCALE = 45.0
STEP = 6.0
DURATIONS = [15, 30, 45, 60, 90, 120, 150]
# Minutes between the starts of 1-minute integrations, white ppm per exposure, OU rms ppm
SCENARIOS = [
    (1, 1000, 100),
    (1, 2000, 300),
    (1, 4000, 600),
    (1, 10000, 1000),
    (5, 2000, 300),
    (60, 2000, 300),
    (1, 2000, 0),
]


def amp(df):
    u = df.u.to_numpy()
    b = df.b.to_numpy()
    r = (df.RE / df.R1).to_numpy()
    return (
        2e6
        * r
        * r
        * FRAC
        / (1 - u / 3)
        * (1 - u + u * np.sqrt(np.maximum(0, 1 - b * b)))
    )


def quant(x, w):
    i = np.argsort(x)
    a = w[i]
    return np.interp([0.16, 0.50, 0.84], (a.cumsum() - 0.5 * a) / a.sum(), x[i])


def inject(t0, dt, total, impact, u, pk):
    """One-minute continuous integration, exposure edges in BJD_TDB (minutes)."""
    t0 = t0[:, None]
    peak = pk[:, None]
    chord = np.sqrt(np.maximum(0, 1 - impact * impact))[:, None]
    u = u[:, None]
    tau = total[:, None] / (2 * chord)

    def antider(z):
        a = np.clip(z, -chord, chord)
        I = a * np.sqrt(
            np.maximum(0, chord * chord - a * a)
        ) + chord * chord * np.arcsin(np.clip(a / chord, -1, 1))
        return a * (1 - u) + 0.5 * u * I

    left = (dt[None, :, 0] - t0) / tau
    right = (dt[None, :, 1] - t0) / tau
    return (
        peak * (antider(right) - antider(left)) / (right - left) / (1 - u + u * chord)
    )


def unit(y):
    norm = np.sqrt(np.sum(y * y, axis=1))
    return y / np.maximum(norm[:, None], 1e-20), norm


def whiten(t, white, red):
    # Covariance is for exposure means. Remove nightly intercept and slope in GLS.
    C = (
        red**2 * np.exp(-abs(t[:, None] - t[None, :]) / RED_SCALE)
        + np.eye(len(t)) * white**2
    )
    L = cholesky(C, lower=True)
    H = solve_triangular(L, np.eye(len(t)), lower=True)
    X = np.column_stack([np.ones(len(t)), t - t.mean()])
    q, _ = np.linalg.qr(H @ X)
    return (H - q @ (q.T @ H)).T


@dataclass
class Night:
    cycle: int
    begin: float
    end: float
    lo: float
    hi: float
    center: np.ndarray
    full: np.ndarray

    def frames(self, step, site):
        a = np.arange(0.0, (self.end - self.begin) * DAYS - 1 + 1e-7, step)
        j = self.begin + (a[:, None] + np.array([0.0, 1.0])) / DAYS
        return site.btjd(j.ravel()).reshape(j.shape) * DAYS


def nights(d, site, base):
    tabs = pd.read_csv(base / "results/nights.csv").set_index("cycle")
    out = []
    cross = d.b.to_numpy() < 1
    half = d.duration_h.to_numpy() * 30
    for k in CYCLES:
        r = tabs.loc[k]
        start, end = site.Time([r.start_UTC, r.end_UTC], scale="utc").jd
        lo, hi = site.btjd(np.array([start + 30 / DAYS, end - 30 / DAYS])) * DAYS
        t0 = (d.tc + k * d.P).to_numpy() * DAYS
        full = cross & (t0 - half >= lo) & (t0 + half <= hi)
        assert abs(full @ d.wt - r.p_full_TESS) < 1e-6
        out.append(Night(k, start, end, lo, hi, t0, full))
    return out


def angles(d, n):
    w = d.wt.to_numpy()
    a, b = n
    freq = d.wt_WD.to_numpy()
    rows = []
    for label, ok in [
        ("Aug17", a.full),
        ("Sep18", b.full),
        ("both", a.full & b.full),
        ("either", a.full | b.full),
    ]:
        pick = d.loc[ok]
        pk = amp(pick)
        dw = pk * 0.004**2 / (2 * pick.RE.to_numpy() ** 2)
        row = dict(
            night=label,
            p_full=w @ ok,
            p_full_noTESS=ok.mean(),
            p_full_no56=ok @ d.wt_ex56,
            p_full_wd=freq @ ok,
            n_full=ok.sum(),
            ess_full=(w @ ok) ** 2 / np.sum(w[ok] ** 2),
        )
        for key, x in [
            ("duration_h", pick.duration_h.to_numpy()),
            ("peak_ppm", pk),
            ("diff_wd_ppm", dw),
        ]:
            row.update(
                {
                    key + "_" + suffix: y
                    for suffix, y in zip(["16", "50", "84"], quant(x, w[ok]))
                }
            )
        rows.append(row)
    return pd.DataFrame(rows)


def bank(nights, frames, period):
    # A fixed grid, not the actual posterior profiles. Scan every 6 min in the first night.
    phase0 = nights[0].lo
    centers = np.arange(phase0, nights[0].hi, STEP)
    t, z = np.meshgrid(centers, np.array(DURATIONS, dtype=float))
    t, z = t.ravel(), z.ravel()
    good = np.ones(len(t), bool)
    model = []
    for n, f in zip(nights, frames):
        mid = t + (n.cycle - nights[0].cycle) * period * DAYS
        ok = (mid - z / 2 >= n.lo) & (mid + z / 2 <= n.hi)
        m = inject(
            mid,
            f,
            z,
            np.sqrt(1 - (z / 150) ** 2),
            np.full(len(t), 0.6),
            np.ones(len(t)),
        )
        good &= ok & ((m > 1e-6).sum(1) >= 2)
        model.append(m)
    return [v[good] for v in model], t[good]


def timing_runs(B, ns, ok, full_p, w, draw, fc, parts, normed, fs, y, label, seed):
    """Score identical noisy injections with and without a timing prior.
    The reference is the true first-night pulse plus an independent N(0,sigma) forecast error.
    We neither add radius information nor move the scheduled nights.
    """
    rng = np.random.default_rng(np.random.SeedSequence([7041, seed]))
    estimate0 = ns[0].center[ok]

    def blank():
        return np.vstack(
            [
                rng.standard_normal((1000, B.shape[1]), dtype="f") @ B.T
                for _ in range(NN // 1000)
            ]
        )

    cal = blank()
    test = blank()
    predicted = estimate0[draw]
    err = rng.standard_normal(NI)
    testtrue = rng.choice(estimate0, size=NN, p=w)
    testerr = rng.standard_normal(NN)
    ref = fc.min()
    ng = np.rint((fc - ref) / STEP).astype(int)

    def center(x):
        return np.clip(np.rint((x - ref) / STEP).astype(int), 0, ng.max())

    # Conditional cutoffs per external prediction (rounded to nearest grid center).
    timings = {}
    rows = []
    for sig in [np.inf, 30.0, 15.0, 5.0]:
        if np.isinf(sig):
            ids = np.zeros(NI, int)
            hold = np.zeros(NN, int)
            inside = np.ones((1, B.shape[0]), bool)
        else:
            ids = center(predicted + sig * err)
            hold = center(testtrue + sig * testerr)
            inside = (
                np.abs(ng[None, :] - np.arange(ng.max() + 1)[:, None]) * STEP <= 2 * sig
            )
        rank = int((1 - FAP) * (NN + 1)) - 1
        cut = np.array([np.partition(cal[:, k].max(1), rank)[rank] for k in inside])
        val = np.where(inside[hold], test, -np.inf).max(1)
        rec = dict(
            plan=label,
            sigma_mid_min=sig if np.isfinite(sig) else "full",
            bank_med=np.median(inside.sum(1)[ids]),
            cut_med=np.median(cut[ids]),
            fpr_check=np.mean(val >= cut[hold]),
            n_inj=NI,
            n_matched=0,
            n_supported=0,
            n_matched_zero=0,
        )
        timings[sig] = (ids, inside, cut, rec)
        rows.append(rec)
    for first in range(0, NI, 1000):
        rngslice = slice(first, first + 1000)
        ind = draw[rngslice]
        noise = rng.standard_normal((len(ind), B.shape[1]), dtype="f")
        signal = y[ind].astype("f")
        for isnull in [True, False]:
            obs = noise if isnull else noise + signal
            score = obs @ B.T
            pieces = np.split(obs, np.cumsum(list(map(len, fs)))[:-1], axis=1)
            for ids, inside, cut, rec in timings.values():
                idx = ids[rngslice]
                z = np.where(inside[idx], score, -np.inf)
                j = z.argmax(1)
                valid = z[np.arange(len(ind)), j] >= cut[idx]
                cos = np.minimum.reduce(
                    [np.sum(a[ind] * b[j], 1) for a, b in zip(parts, normed)]
                )
                matched = valid & (cos >= 0.5)
                if isnull:
                    rec["n_matched_zero"] += matched.sum()
                else:
                    support = np.minimum.reduce(
                        [np.sum(p * b[j], 1) for p, b in zip(pieces, normed)]
                    )
                    rec["n_matched"] += matched.sum()
                    rec["n_supported"] += (matched & (support >= 2)).sum()
    for rec in rows:
        rec["p_rec_if_full"] = rec["n_matched"] / NI
        rec["p_rec_and_full"] = rec["p_rec_if_full"] * full_p
        rec["p_supported_if_full"] = rec["n_supported"] / NI if len(ns) > 1 else np.nan
        rec["p_zero_match"] = rec["n_matched_zero"] / NI
    return rows


def false_alarm_wrong(B, fs, white, red, cutoff, seed):
    """Inject OU noise while still calibrating and searching as white noise only."""
    rng = np.random.default_rng(np.random.SeedSequence([7351, seed]))
    bases = np.split(B, np.cumsum(list(map(len, fs)))[:-1], axis=1)
    wrong = []
    for f, m in zip(fs, bases):
        t = f.mean(1)
        c = np.eye(len(t)) + (red / white) ** 2 * np.exp(
            -np.abs(t[:, None] - t[None, :]) / RED_SCALE
        )
        wrong.append(m @ cholesky(c, lower=True))
    test = np.hstack(wrong).astype("f")
    return np.mean(
        np.concatenate(
            [
                (rng.standard_normal((1000, B.shape[1]), dtype="f") @ test.T).max(1)
                for _ in range(NN // 1000)
            ]
        )
        >= cutoff
    )


def calibrate(B, rng):
    def blank():
        # Projected templates are orthogonal to the removed baselines.
        return np.concatenate(
            [
                (rng.standard_normal((1000, B.shape[1]), dtype="f") @ B.T).max(1)
                for _ in range(NN // 1000)
            ]
        )

    scores = blank()
    cutoff = np.partition(scores, int((1 - FAP) * (NN + 1)) - 1)[
        int((1 - FAP) * (NN + 1)) - 1
    ]
    return cutoff, np.mean(blank() >= cutoff)


def experiment(d, ns, fs, step, white, red, label, seed, timing):
    rng = np.random.default_rng(np.random.SeedSequence([SEED, seed]))
    ok = np.logical_and.reduce([n.full for n in ns])
    w = d.wt.to_numpy()[ok]
    case = d.loc[ok]
    p_full = w.sum()
    w = w / p_full
    draw = rng.choice(len(case), size=NI, p=w)
    scale = 0.004**2 / (2 * case.RE.to_numpy() ** 2)
    sig = []
    model = []
    normed = []
    parts = []
    sampled = np.ones(len(case), bool)
    grid, fc = bank(ns, fs, d.P.median())
    for n, f, templates in zip(ns, fs, grid):
        W = whiten(f.mean(1), white, red)
        X = templates @ W
        model.append(X)
        normed.append(unit(X)[0].astype("f"))
        prof = []
        for group in np.array_split(
            np.arange(len(case)), max(1, int(np.ceil(len(case) / 800)))
        ):
            c = case.iloc[group]
            prof.append(
                inject(
                    n.center[ok][group],
                    f,
                    c.duration_h.to_numpy() * 60,
                    c.b.to_numpy(),
                    c.u.to_numpy(),
                    amp(c),
                )
            )
        signal = np.vstack(prof)
        sampled &= (signal > 1e-3).sum(1) >= 2
        Y = signal @ W
        sig.append(Y)
        parts.append(unit(Y)[0].astype("f"))
    B = unit(np.hstack(model))[0].astype("f")
    y = np.hstack(sig)
    S = unit(y)[1]
    delta = S * scale
    cutoff, fpr = calibrate(B, rng)
    bad = np.nan
    if step == 1 and white == 2000 and red == 0:
        bad = false_alarm_wrong(B, fs, white, 300, cutoff, seed)
    if step == 1 and white == 2000 and red == 300:
        timing.extend(
            timing_runs(
                B, ns, ok, p_full, w, draw, fc, parts, normed, fs, y, label, seed
            )
        )

    fit = []
    common = []
    wrong = []
    zero = []
    for first in range(0, NI, 1000):
        ind = draw[first : first + 1000]
        residuals = rng.standard_normal((len(ind), B.shape[1]), dtype="f")
        void = residuals @ B.T
        j0 = np.argmax(void, axis=1)
        cos0 = np.minimum.reduce(
            [np.sum(x[ind] * t[j0], 1) for x, t in zip(parts, normed)]
        )
        zero.extend((void.max(1) >= cutoff) & (cos0 >= 0.5) & sampled[ind])
        obs = residuals + y[ind].astype("f")
        scores = obs @ B.T
        j = np.argmax(scores, axis=1)
        z = scores[np.arange(len(ind)), j]
        cos = np.minimum.reduce(
            [np.sum(x[ind] * t[j], 1) for x, t in zip(parts, normed)]
        )
        refit = np.column_stack(
            [
                np.sum(m[j] * e, 1)
                for m, e in zip(
                    normed, np.split(obs, np.cumsum(list(map(len, fs)))[:-1], axis=1)
                )
            ]
        )
        true = sampled[ind] & (cos >= 0.5)
        fit.extend((z >= cutoff) & true)
        common.extend((z >= cutoff) & true & (refit.min(1) >= 2))
        wrong.extend((z >= cutoff) & ~true)
    rec = np.mean(fit)
    rep = np.mean(common)
    return dict(
        plan=label,
        interval_min=step,
        white_ppm=white,
        red_ppm=red,
        exp_count=B.shape[1],
        bank=len(B),
        p_full=p_full,
        p_2points_if_full=w @ sampled,
        cut01=cutoff,
        fpr_check=fpr,
        n_inj=NI,
        recovered=sum(fit),
        p_rec_if_full=rec,
        p_rec_and_full=p_full * rec,
        p_other_peak_if_full=np.mean(wrong),
        p_match_zero=np.mean(zero),
        p_support_both_if_full=rep if len(ns) == 2 else np.nan,
        p_support_both_and_full=p_full * rep if len(ns) == 2 else np.nan,
        p_oracle_if_full=w @ ndtr(S - ndtri(1 - FAP)),
        snr_med=quant(S, w)[1],
        delta_snr_med=quant(delta, w)[1],
        p_sep3_oracle=w @ ndtr(delta - 3),
        fpr_white_assumed_red300=bad,
    )


def main(args):
    sys.path.insert(0, str(args.base))
    import schedule as site

    d = pd.read_csv(args.draws)
    assert len(d) == 30000 and abs(d.wt.sum() - 1) < 1e-7
    ns = nights(d, site, args.base)
    args.out.mkdir(exist_ok=True, parents=True)
    geo = angles(d, ns)
    print(geo.to_string(index=False), flush=True)
    geo.to_csv(args.out / "geometry.csv", index=False, float_format="%.9g")
    rows = []
    timing = []
    grids = {s: [n.frames(s, site) for n in ns] for s in set(x[0] for x in SCENARIOS)}
    for idx, (step, W, R) in enumerate(SCENARIOS):
        for k, (label, j) in enumerate(
            [("Aug17", [0]), ("Sep18", [1]), ("both", [0, 1])]
        ):
            row = experiment(
                d,
                [ns[i] for i in j],
                [grids[step][i] for i in j],
                step,
                W,
                R,
                label,
                idx * 3 + k,
                timing,
            )
            rows.append(row)
            print(
                label,
                step,
                W,
                R,
                "recovery, absolute, FPR, delta:",
                *[
                    round(row[z], 5)
                    for z in [
                        "p_rec_if_full",
                        "p_rec_and_full",
                        "fpr_check",
                        "delta_snr_med",
                    ]
                ],
                flush=True
            )
    pd.DataFrame(timing).to_csv(
        args.out / "timing.csv", index=False, float_format="%.9g"
    )
    pd.DataFrame(rows).to_csv(args.out / "power.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("draws", type=Path)
    p.add_argument("--base", type=Path, default=HERE.parents[1] / "tic")
    p.add_argument("--out", type=Path, default=HERE)
    main(p.parse_args())
