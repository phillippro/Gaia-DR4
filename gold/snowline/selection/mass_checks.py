"""Reassign stellar masses at fixed astrometric mass function, then reselect."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import MJ, OUTPUT, GROUPS, groups, band, log_radius, write
from frames import raw, DEFAULT_ARCHIVE, require
from overlap import invert
from scaling import point, align
from peaks import multiple_modes


def possible():
    d, g = raw(DEFAULT_ARCHIVE)
    x = d[d.o_ok & d.clean & d.o_flag_bits.eq(0) & d.d.le(500)].copy().sort_index()
    # Keep every possible entrant. The extreme mass functions arise at
    # opposite corners of the stellar and fitted-companion selection box.
    m = x.om / MJ
    x["fm"] = m ** 3 / (m + x.M1) ** 2
    lo = (5 / MJ) ** 3 / (1.4 + 5 / MJ) ** 2
    hi = (20 / MJ) ** 3 / (0.6 + 20 / MJ) ** 2
    x = x[x.fm.between(lo, hi)].copy()
    x["gold"] = g.m1_msun.reindex(x.index)
    x["base"] = x.M1.between(0.6, 1.4) & x.om.ge(5) & x.om.lt(20)
    require(
        x.base.sum() == 461 and (x.base & x.gold.notna()).sum() == 204, "Missing reference stars"
    )
    require(
        np.allclose(x.om, invert(x.fm.to_numpy(), x.M1.to_numpy()), rtol=1.0e-10),
        "Changed mass function",
    )
    return x


def recut(x, host):
    m = invert(x.fm.to_numpy(), host)
    keep = (host >= 0.6) & (host <= 1.4) & (m >= 5) & (m < 20)
    return m, keep


def scenario(x, host, label):
    m, k = recut(x, host)
    old = x.base.to_numpy()
    d = pd.DataFrame(dict(days=x.o_P[k].to_numpy(), host_msun=host[k], mass_mj=m[k]))
    ab, score = point(d)
    row = dict(
        case=label,
        n=len(d),
        joined=int((~old & k).sum()),
        left=int((old & ~k).sum()),
        shifted=int((old & k & (groups(x.M1) != groups(host))).sum()),
        alpha=ab[0],
        centre_au=10 ** ab[1],
        score=score,
        central=int(np.sum(band(d.days, d.host_msun, d.mass_mj) == "centre")),
    )
    g = groups(d.host_msun)
    for group in GROUPS:
        v = d.days.to_numpy()[g == group]
        row["n_" + group] = len(v)
        row["mode_" + group] = multiple_modes(v[None, :])[0]
    row["ratio"] = row["mode_high"] / row["mode_low"]
    return row


def trials(x, z, start, sigma, bootstrap):
    v = x.M1.to_numpy()
    initial = x.base.to_numpy()
    rng = np.random.default_rng([221211, int(100 * sigma), int(bootstrap)])
    records = []
    for offset in range(0, z, 96):
        n = min(96, z - offset)
        host = v * np.exp(sigma * rng.standard_normal((n, len(x))))
        mass, k = recut(x, host)
        period = x.o_P.to_numpy()
        lx = np.log10(host)
        ly = log_radius(period, host, mass) + np.log10(2.7)
        weights = k.astype(float)
        # Resample within each perturbed list of detections, fixing its new size.
        if bootstrap:
            for w in weights:
                w[:] = rng.multinomial(int(w.sum()), w / w.sum())
        shifts = align(lx, ly, weights, start)
        require(np.isfinite(shifts).all(), "Invalid stellar-mass error fit")
        for i in np.flatnonzero(shifts[:, 2] > 1.0e-5):
            ix = np.repeat(np.arange(len(x)), weights[i].astype(int))
            d = pd.DataFrame(dict(host_msun=host[i, ix], mass_mj=mass[i, ix], days=period[ix]))
            shifts[i, :2] = point(d)[0]
        bins = band(period, host, mass)
        records.append(
            np.column_stack(
                [
                    shifts[:, 0],
                    10 ** shifts[:, 1],
                    k.sum(1),
                    (k & ~initial).sum(1),
                    (~k & initial).sum(1),
                    (k & (host >= 1.0)).sum(1),
                    (k & (bins == "centre")).sum(1),
                    shifts[:, 2] > 1.0e-5,
                ]
            )
        )
    a = np.vstack(records)
    row = dict(
        sigma_lnM=sigma,
        host_bootstrap=int(bootstrap),
        replicates=len(a),
        refits=int(a[:, -1].sum()),
    )
    for j, key in enumerate(("alpha", "centre_au", "n", "joined", "left", "high", "central")):
        for col, q in zip(("lo", "median", "hi"), [0.025, 0.5, 0.975]):
            row[key + "_" + col] = np.quantile(a[:, j], q)
    # The counts above always describe the recut list, before multinomial resampling.
    return row


def run(out, rep):
    x = possible()
    v = x.M1.to_numpy()
    scales = [
        ("baseline", v),
        ("gold_where_available", x.gold.fillna(x.M1).to_numpy()),
        ("offset_minus10", 0.90 * v),
        ("offset_minus05", 0.95 * v),
        ("offset_plus05", 1.05 * v),
        ("offset_plus10", 1.10 * v),
        ("compress_log", v ** 0.8),
        ("expand_log", v ** 1.2),
    ]
    rows = [scenario(x, arr, key) for key, arr in scales]
    write(rows, "stellar_scales", out)
    print(
        pd.DataFrame(rows)[["case", "n", "joined", "left", "alpha", "ratio"]].to_string(
            index=False
        ),
        flush=True,
    )
    base = rows[0]
    a, b = base["alpha"], np.log10(base["centre_au"])
    require(abs(a - 0.35499) < 0.0001 and base["central"] == 256, "Reference fit mismatch")
    values = []
    for sigma in [0.05, 0.10]:
        for boot in [False, True]:
            r = trials(x, rep, [a, b], sigma, boot)
            values.append(r)
            print(
                "Sigma",
                sigma,
                "bootstrap",
                boot,
                "alpha median and 95% range",
                np.round([r[k] for k in ("alpha_median", "alpha_lo", "alpha_hi")], 3),
                flush=True,
            )
    write(values, "stellar_scatter", out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUTPUT)
    cli.add_argument("--rep", type=int, default=4096)
    args = cli.parse_args()
    run(args.out, args.rep)
