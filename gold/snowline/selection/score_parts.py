"""What drives the held-out epoch score? Split by count, fitted orbit and sky.

Use the same 448 nearby detections throughout. Fold zero withholds sky half A.
Draw zero uses all sampled schedules exactly once. Every other draw resamples
whole simulated stars in each of the twelve actual census strata.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import OUTPUT, require, write
from model import Response
from orbit_integrals import SUMMARY
from physical import (
    comparisons,
    comparisons_by_fold,
    data_frames,
    design,
    integrated,
    likelihood,
    population_weight,
)
from velocity_native import posteriors
from volume import sample, N_PER_CELL, PARTS
from volume_joint import LAWS, LOG_P, integral
from volume_power import trials

NREP = 1024
FAMILIES = ("static", "smooth", "period", "radius", "linear", "moving", "quadratic")
TERMS = ("counts", "conditional", "total")


def rates_per_star(data, noise):
    """Integrate over orbit trials before resampling any hosts."""
    hosts = sample().sort_values(["stratum", "star"]).reset_index(drop=True)
    key = pd.Index(hosts.star)
    np.testing.assert_array_equal(hosts.stratum, np.repeat(np.arange(PARTS), N_PER_CELL))
    x, t = [a[a.noise.eq(noise)].copy() for a in data]
    k = x.block.nunique()
    require(
        k == t.block.nunique() == 3 and len(x) + len(t) == 28 * k * len(hosts),
        "Incomplete survey library",
    )
    require(key.is_unique and set(x.star) == set(key) == set(t.star), "Changed trial hosts")
    c = np.zeros(len(key))
    for d in [x, t]:
        c += np.bincount(key.get_indexer(d.star), d.control, minlength=len(key))
    z = t.loc[t.selected]
    b = np.bincount(key.get_indexer(z.star), z.area / z.weight, minlength=len(key)) / (k * LOG_P)
    v = x.loc[x.selected].copy()
    # Each stratum has exactly 128 trial stars. Do not apply expansion weights twice.
    v["area"] /= v.weight
    r = Response(v, PARTS)
    cols = []
    h = hosts.host_msun.to_numpy()
    loc = key.get_indexer(v.star)
    np.testing.assert_array_equal(h[loc], r.host)
    for law in LAWS:
        w = r.weight(law) / integral(h, law)[loc]
        cols.append(np.bincount(loc, w, minlength=len(key)) / k)
    m = np.column_stack([*cols, b, c / (k * 28)])
    return m.reshape(PARTS, N_PER_CELL, len(LAWS) + 2)


def resample_rates(m, rep=NREP):
    rng = np.random.default_rng(26122483)
    per = 1.0 / N_PER_CELL
    first = m.mean(axis=1)
    weights = rng.multinomial(N_PER_CELL, np.full(N_PER_CELL, per), size=(rep, PARTS))
    draws = np.einsum("rci,cij->rcj", weights.astype(float) * per, m, optimize=True)
    x = np.concatenate([first[None], draws])
    require(
        (x[:, :, :-1] > 0).all() and (x >= 0).all() and (x < 1).all(), "Invalid detection rates"
    )
    return x[:, :, :-2], x[:, :, -2], x[:, :, -1]


def original_fit(rates, info, d, n, k, noise):
    """Independent full-grid check and candidate-conditioned analysis on these same stars."""
    cell = d.stratum.to_numpy()
    cond = likelihood("target", info, cell, None, k, rates, False)
    joint = likelihood("survey", info, cell, n, k, rates, True)
    rows = []
    for score, method in [(cond, "fixed"), (joint, "joint")]:
        head = dict(noise=noise, model=method)
        for row in comparisons_by_fold("target" if method == "fixed" else "survey", score, k, head):
            if row["fold"].startswith("sky") and row["comparison"] in FAMILIES:
                rows.append(row)
    return rows


def optimize(detected, rates, train, missing):
    """Fit the three normalizations and global twin rate for each law using training cells."""
    s, t, b = rates
    u, f = design("survey")
    val = np.zeros((len(s), len(LAWS), len(u)))
    moved = []
    for g in range(3):
        cells = np.flatnonzero(train & (np.arange(PARTS) // 4 == g))
        require(len(cells) == 2, "Changed sky split")
        a = np.broadcast_to(detected[cells].sum(0), (len(s), *detected.shape[1:])).copy()
        for j in cells:
            q = (
                s[:, j, :, None, None] * f
                + t[:, j, None, None, None] * u[:, None]
                + b[:, j, None, None, None] * (1.0 - f - u[:, None])
            )
            a += missing[j] * np.log1p(-q)
        val += a.max(axis=3)
        moved.append(a.argmax(axis=3))
    iu = val.argmax(axis=2)
    idx = (np.arange(len(s))[:, None], np.arange(len(LAWS))[None, :], iu)
    jf = np.stack([g[idx] for g in moved], axis=2)
    return val[idx], iu, jf


def predict(detected, rates, mask, n, k, noise, offset=0):
    """Both directions use a fresh stationary comparator chosen from only the training stars."""
    s, t, b = rates
    u, f = design("survey")
    comp = comparisons()
    j = np.arange(len(s))
    score, iu, jf = optimize(detected, rates, ~mask, n - k)
    out = []
    for family in FAMILIES:
        use = comp[family]
        winner = use[score[:, use].argmax(1)]
        ii = iu[j, winner]
        for c in np.flatnonzero(mask):
            rate = jf[j, winner, c // 4]
            v = u[ii]
            a = f[ii, rate]
            q = a * s[j, c, winner] + v * t[:, c] + (1.0 - a - v) * b[:, c]
            require((q > 0).all() and (q < 1).all(), "No finite held-out probability")
            fit = detected[c, winner, ii, rate]
            missing = (n[c] - k[c]) * np.log1p(-q)
            out.append(
                pd.DataFrame(
                    dict(
                        noise=noise,
                        draw=j + offset,
                        half=c % 2,
                        stratum=c,
                        comparison=family,
                        index=winner,
                        twin=v,
                        fraction=a,
                        expected=q * n[c],
                        selected=k[c],
                        stars=n[c],
                        counts=k[c] * np.log(q) + missing,
                        conditional=fit - k[c] * np.log(q),
                        total=fit + missing,
                    )
                )
            )
    return pd.concat(out, ignore_index=True)


def differences(p):
    key = ["noise", "draw", "stratum"]
    base = p[p.comparison.eq("static")].set_index(key)
    require(base.index.is_unique and len(base) * len(FAMILIES) == len(p), "Bad reference counts")
    q = p.merge(
        base[list(TERMS)],
        how="left",
        left_on=key,
        right_index=True,
        suffixes=("", "_ref"),
        validate="many_to_one",
    )
    for term in TERMS:
        q[term] -= q.pop(term + "_ref")
    np.testing.assert_allclose(q.total, q.counts + q.conditional, atol=1.0e-9)
    return q


def summarize(v):
    z = v.groupby(["noise", "draw", "comparison"], as_index=False)[list(TERMS)].sum()
    rows = []
    for (noise, fam), a in z.groupby(["noise", "comparison"]):
        for term in TERMS:
            x = a[a.draw > 0][term].to_numpy()
            lo, mid, hi = np.quantile(x, [0.025, 0.5, 0.975])
            value = a[a.draw == 0][term].item()
            rows.append(
                dict(
                    noise=noise,
                    comparison=fam,
                    term=term,
                    replicates=len(x),
                    observed=value,
                    lo=lo,
                    median=mid,
                    hi=hi,
                    above=np.mean(x > 1.0e-8),
                )
            )
    return z, pd.DataFrame(rows)


def run(out, rep=NREP):
    d, n, k = data_frames("survey")
    sid, h, raw, metrics = posteriors("survey")
    np.testing.assert_array_equal(sid, d.source_id)
    np.testing.assert_allclose(h, d.host_msun, rtol=1.0e-11)
    priors = population_weight(h, raw)
    meta = {key: metrics[:, :, i] for i, key in enumerate(SUMMARY)}
    info = next(integrated(meta, priors))[1]
    data = (trials(), trials(profile="twins"))
    original, allrows = [], []
    for noise in ("synthetic", "residual"):
        rates = resample_rates(rates_per_star(data, noise), rep)
        zero = rates[0][0].T, rates[1][0], rates[2][0]
        original.extend(original_fit(zero, info, d, n, k, noise))
        # With n=k the missing term disappears. Save just the selected-data contribution.
        detected = likelihood("survey", info, d.stratum.to_numpy(), k, k, zero, True)
        print(noise, "fitting", rep, "resamples of whole schedules", flush=True)
        for start in range(0, rep + 1, 32):
            batch = tuple(a[start : start + 32] for a in rates)
            for half in range(2):
                allrows.append(
                    predict(detected, batch, np.arange(PARTS) % 2 == half, n, k, noise, start)
                )
    tab = differences(pd.concat(allrows, ignore_index=True))
    ref = pd.DataFrame(original)
    exact = tab[tab.draw.eq(0)].copy()
    for r in ref[ref.model.eq("joint")].itertuples():
        a = exact[
            (exact.noise == r.noise)
            & (exact.half == int(r.fold[-1]))
            & (exact.comparison == r.comparison)
        ]
        require(len(a) == 6 and (a["index"] == r.index).all(), "Changed the training winner")
        np.testing.assert_allclose(a.total.sum(), r.relative_evaluation, atol=1.0e-8)
    total, summary = summarize(tab)
    write(ref, "score_fits", out)
    write(exact, "score_cells", out)
    write(total, "score_resamples", out)
    write(summary, "score_parts", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=NREP)
    a = p.parse_args()
    if a.rep < 1 or (a.rep != NREP and a.out.resolve() == OUTPUT.resolve()):
        p.error("Use a positive replication count and a fresh output path for a short run.")
    run(a.out, a.rep)
