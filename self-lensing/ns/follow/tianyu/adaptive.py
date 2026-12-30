"""Propagate nominal robust_6 synthetic RV measurements through dynamic Tianyu blocks."""

import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd
from power import whiten, inject, amp, unit, DURATIONS, HERE, NN, CYCLES

sys.path.insert(0, str(HERE.parent / "rv"))
from validate import fit, noise
from design import calc, bary, F


def rv(d):
    n = 4096
    p = pd.read_csv(HERE.parent / "rv/plans.csv").query("plan=='robust_6'")
    t = p.BTJD.to_numpy()
    assert len(t) == 6
    w = d.wt.values * (d.b.values < 1)
    idx = np.random.default_rng(210127).choice(len(d), n, p=w / w.sum())
    truth = d[F].values[idx]
    v = calc(truth, t) + 0.5 * noise(2 * n)[:n, :6] + 18.5
    pred, _ = fit(
        t,
        v,
        0.5,
        d[F].mean().values,
        np.linalg.cholesky(d[F].cov().to_numpy()),
        np.eye(6) - 1 / 6,
    )
    return d.iloc[idx], pred[:, 1, None] + pred[:, 0, None] * np.array(CYCLES), w.sum()


def simulate(d, pred, pc, vis, h, nn):
    # One step per minute in BJD. Ignore within-night variations in the barycentric correction.
    rng = np.random.default_rng(230119 + h * 100 + nn)
    n = 60 * h
    lo, hi = np.array(
        [bary([r.start_CST, r.end_CST]) for r in vis.iloc[:nn].itertuples()]
    ).T
    left = np.clip(pred[:, :nn] - n / 2880, lo, hi - n / 1440)
    mid = (d.tc.values[:, None] + d.P.values[:, None] * CYCLES[:nn] - left) * 1440
    half = d.duration_h.values[:, None] * 30
    good = ((mid >= half + 30) & (mid <= n - 30 - half)).all(1)
    prob = pc * good.mean()
    if nn == 1:
        check = pd.read_csv(HERE.parent / "rv/blocks.csv").query(
            'plan=="robust_6" and noise_kms==0.5 and block_h==@h'
        )
        assert abs(prob - check.adaptive.iloc[0]) < 1e-7
    fc = np.rint((pred[:, :nn] - left) * 240).astype(int) * 6
    fc = np.clip(fc, 42, n - 42)
    time = np.arange(n)
    edges = np.c_[time, time + 1]
    W = whiten(time, 2000.0, 300.0)
    offsets, duration = np.meshgrid(np.arange(-30, 31, 6), np.asarray(DURATIONS, float))
    off, z = offsets.ravel(), duration.ravel()
    cache = {}
    for center in np.unique(fc[good]):
        t = center + off
        valid = (t >= z / 2 + 30) & (t <= n - z / 2 - 30)
        prof = inject(
            t,
            edges,
            z,
            np.sqrt(1 - (z / 150) ** 2),
            np.full(len(z), 0.6),
            np.ones(len(z)),
        )
        cache[center] = (prof @ W, valid)
    matched = passed = zero = events = 0
    faps = []
    cuts = []
    reps = 5
    for anchors, number in zip(*np.unique(fc[good], axis=0, return_counts=True)):
        j = (fc == anchors).all(1) & good
        g = d.loc[j]
        q = np.logical_and.reduce([cache[a][1] for a in anchors])
        banks = [cache[a][0][q] for a in anchors]
        B = unit(np.hstack(banks))[0]
        # For each candidate-grid layout sample the exact score covariance.
        e, u = np.linalg.eigh(B @ B.T)
        L = u * np.sqrt(np.maximum(e, 0))

        def null():
            return (rng.standard_normal((NN, len(e))) @ L.T).max(1)

        rank = int(0.99 * (NN + 1)) - 1
        cut = np.partition(null(), rank)[rank]
        cuts.extend([cut] * number)
        faps.extend([np.mean(null() >= cut)] * number)
        profiles = [
            inject(
                mid[j, k],
                edges,
                g.duration_h.values * 60,
                g.b.values,
                g.u.values,
                amp(g),
            )
            @ W
            for k in range(nn)
        ]
        signals = np.hstack(profiles)
        data = np.repeat(signals, reps, axis=0)
        eps = rng.standard_normal(data.shape)
        cos = np.minimum.reduce(
            [unit(a)[0] @ unit(b)[0].T for a, b in zip(profiles, banks)]
        )
        for with_pulse in [0, 1]:
            y = data * with_pulse + eps
            s = y @ B.T
            b = s.argmax(1)
            detected = (s.max(1) >= cut) & (cos[np.arange(len(y)) // reps, b] >= 0.5)
            if with_pulse:
                matched += detected.sum()
                events += len(y)
                zparts = np.minimum.reduce(
                    [
                        np.sum(unit(m)[0][b] * data_part, axis=1)
                        for m, data_part in zip(banks, np.split(y, nn, axis=1))
                    ]
                )
                passed += (detected & (zparts >= 2)).sum()
            else:
                zero += detected.sum()
    return dict(
        plan="Aug17" if nn == 1 else "both",
        hours_each=h,
        n_rv=6,
        rv_sigma_kms=0.5,
        n_cross=len(d),
        n_full=good.sum(),
        p_full=prob,
        cut_med=np.median(cuts),
        fpr_check=np.mean(faps),
        n_inj=events,
        n_rec=matched,
        p_zero_match=zero / events,
        p_rec_if_full=matched / events,
        p_rec_and_full=matched / events * prob,
        p_supported_and_full=passed / events * prob if nn == 2 else np.nan,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("draws", type=Path)
    p.add_argument("--base", type=Path, default=HERE.parents[1] / "tic")
    p.add_argument("--out", type=Path, default=HERE)
    a = p.parse_args()
    d, pred, pc = rv(pd.read_csv(a.draws))
    vis = pd.read_csv(a.base / "results/nights.csv").set_index("cycle").loc[CYCLES]
    result = []
    for h in [4, 5, 6]:
        for nn in [1, 2]:
            row = simulate(d, pred, pc, vis, h, nn)
            print(row, flush=True)
            result.append(row)
    a.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(result).to_csv(
        a.out / "adaptive.csv", index=False, float_format="%.9g"
    )
