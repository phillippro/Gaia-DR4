"""J0844+1208. A second bright Gaia source and a warning about stellar RVs."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from inventory import read, save
from orbits import EPOCH, design, projected, scans, wave
from primary_visits import read_file
from stellar_rv import table

A1 = "602033301117138560"
A2 = "602033301117138432"
B = "602033399901490560"


def alternate(d):
    # Repeat the parent's optional catalogue model without endorsing a physical orbit.
    n = next(
        r
        for r in read("input/nss.csv")
        if r["source_id"] == A1 and r["solution_type"] == "OrbitalAlternative"
    )
    p, e, tp = [float(n[k]) for k in ("period", "eccentricity", "t_periastron")]
    m = 2 * np.pi * np.remainder((d.day.values - EPOCH - tp) / p, 1.0)
    lo, hi = m - e, m + e
    for _ in range(55):
        f = (lo + hi) * 0.5
        take = f - e * np.sin(f) < m
        lo[take] = f[take]
        hi[~take] = f[~take]
    assert np.max(np.abs(f - e * np.sin(f) - m)) < 1.0e-12
    x, y = np.cos(f) - e, np.sin(f) * np.sqrt(1.0 - e ** 2)
    return np.column_stack([x * d.u, y * d.u, x * d.v, y * d.v])


def matched(a, b):
    """Use the selection and small reference-frame correction of moons/resolved.py."""
    t, u, v = a[["day", "u", "v"]].values.T
    ok = (abs(t[:, None] - b.day.values) * 86400 < 60.0) & (
        u[:, None] * b.u.values + v[:, None] * b.v.values > 0.999999
    )
    i, j = np.nonzero(ok & (ok.sum(axis=0) == 1) & (ok.sum(axis=1)[:, None] == 1))
    left, right = [x.iloc[index].reset_index(drop=True) for x, index in [(a, i), (b, j)]]
    X = design(b)
    if b.source_id.iloc[0] == A1:
        X = np.column_stack([X, alternate(b)])
    p = np.linalg.lstsq(X / b.sigma.values[:, None], b.y.values / b.sigma.values, rcond=None)[0]
    corr = (design(right) - design(left))[:, :7] @ p[:7]
    d = left.assign(
        y=left.y - right.y + corr,
        sigma=np.hypot(left.sigma, right.sigma),
        correction_mas=corr,
        ref_id=right.transit_id,
        second_colour=right.colour,
    )
    if b.source_id.iloc[0] == A1:
        d[["alt0", "alt1", "alt2", "alt3"]] = alternate(right)
    return d


def series():
    f, counts, _ = read_file(Path("raw/rv_j0844_al.csv"))
    assert set(counts) == {A2}
    alt = f[~f.multi].reset_index(drop=True)
    alt.to_csv("results/j0844_second.csv", index=False)
    b, a = scans(B), scans(A1)
    t1, t2 = matched(b, a), matched(b, alt)
    chk = [r for r in read("input/relative_visits.csv") if r["source_id"] == B]
    assert list(t1.transit_id) == [r["transit_id"] for r in chk]
    assert list(t1.ref_id) == [r["reference_transit_id"] for r in chk]
    np.testing.assert_allclose(
        t1.correction_mas, [float(r["correction_mas"]) for r in chk], rtol=0.0, atol=1.0e-10
    )
    common = set(t1.transit_id) & set(t2.transit_id)
    z = {"B": b, "A1": a, "A2": alt, "B-A1": t1, "B-A2": t2, "A2-A1": matched(alt, a)}
    for key, frame in [("B-A1", t1), ("B-A2", t2)]:
        z[key + " common"] = frame[frame.transit_id.isin(common)].reset_index(drop=True)
    pd.concat(
        [x.assign(pair=k) for k, x in z.items() if "-" in k and "common" not in k],
        ignore_index=True,
    ).to_csv("results/j0844_pairs.csv", index=False)
    return z


def templates():
    for dataset, source in [("joint", "joint_shapes"), ("relative", "prior_relative_shapes")]:
        for r in read("input/" + source + ".csv"):
            if r["source_id"] == B:
                yield dataset, r


def astrometry(z):
    out = []
    for tag, d in z.items():
        for use in [True, False] if "A1" in tag else [False]:
            X = design(d)
            if "-" in tag:
                X = np.column_stack([X, d.second_colour])
            if use:
                X = np.column_stack(
                    [X, alternate(d) if tag == "A1" else d[["alt0", "alt1", "alt2", "alt3"]].values]
                )
            s = d.sigma.values
            y = d.y.values / s
            X = X / s[:, None]
            q = np.linalg.qr(X, mode="reduced")[0]
            resid = lambda v: v - q @ (q.T @ v)
            a = resid(y)
            scale = np.sqrt(a @ a / (len(d) - len(q.T)))
            for label, r in templates():
                theta = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
                c = np.array([float(r[k]) for k in "AFBG"])
                h = resid(wave(d, *theta) / s[:, None])
                u = h @ c
                beta = a @ u / (u @ u)
                sig = scale / np.linalg.norm(u)
                free = np.linalg.lstsq(h, a, rcond=None)[0]
                out.append(
                    dict(
                        series=tag,
                        alt_A1=use,
                        visits=len(d),
                        groups=1 + sum(np.diff(d.day) > 7.0),
                        scale=scale,
                        chi0=a @ a,
                        source=label,
                        window=r["window"],
                        period_d=theta[0],
                        axis_mas=r["axis_mas"],
                        multiplier=beta,
                        se=sig,
                        gain_fixed=(2 * a @ u - u @ u) / scale ** 2,
                        gain_reversed=(-2 * a @ u - u @ u) / scale ** 2,
                        gain_free=np.linalg.norm(h @ free) ** 2 / scale ** 2,
                        free_axis=np.linalg.norm(free.reshape(2, 2), 2),
                        prior_wild_union=r["wild_union"],
                        prior_gaussian_union=r["gaussian_union"],
                    )
                )
    save("results/j0844_astro.csv", out)


def gaia():
    series = {}
    for name, sid, files in [
        ("A1", A1, ["raw/transits_14.csv"]),
        ("A2", A2, ["raw/rv_j0844_rvs.csv"]),
    ]:
        r = [
            q
            for f in files
            for q in read(f)
            if q["source_id"] == sid and q["rv_validity_flag"].lower() == "true"
        ]
        assert len(r) == (13 if name == "A1" else 12)
        series[name] = sorted(r, key=lambda q: float(q["obs_time_rv"]))
    save(
        "results/j0844_gaia_rv.csv",
        [dict(component=k, **r) for k, data in series.items() for r in data],
    )
    out = []
    for k, rows in series.items():
        t, y, s = np.array(
            [
                [float(r[x]) for r in rows]
                for x in ("obs_time_rv", "radial_velocity", "radial_velocity_error")
            ]
        )
        t -= EPOCH
        for extra in [0.0, 0.5, 1.0]:
            w = 1.0 / (s ** 2 + extra ** 2)
            v0 = np.average(y, weights=w)
            chi = np.sum(w * (y - v0) ** 2)
            for label, r in templates():
                if label != "relative":
                    continue
                theta = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
                u, K = projected([float(r[k]) for k in "AFBG"], t, *theta, float(r["parallax_mas"]))
                u -= np.average(u, weights=w)
                cost = np.dot(u * w, u) - 2 * abs(np.dot(u * w, y - v0))
                out.append(
                    dict(
                        component=k,
                        n=len(t),
                        jitter=extra,
                        mean=v0,
                        median_error=np.median(s),
                        chi0=chi,
                        dof=len(t) - 1,
                        window=r["window"],
                        period_d=theta[0],
                        K_kms=K,
                        cost=cost,
                    )
                )
    save("results/j0844_gaia_checks.csv", out)


def quality():
    q = table("har2_context")
    assert len(q) == 28
    rows = []
    for r in q:
        rows.append(
            dict(
                date=r["TimeId"][:10],
                program=r["ProgID"],
                name=r["Target"],
                bjd=r["BJD"],
                rv_ms=r["DRVmlcnzp"],
                drs_ms=r["RVdrsnzp"],
                Halpha=r["Halpha"],
                fwhm_kms=r["FWHMDRS"],
                contrast=r["Contrast"],
                snr=r["SNRDRS"],
                bis=r["BIS"],
                jan5_9="2018-01-05" <= r["TimeId"][:10] <= "2018-01-09",
            )
        )
    save("results/j0844_harps.csv", rows)
    d = pd.DataFrame(rows)
    stats = []
    for k in ("rv_ms", "drs_ms", "Halpha", "fwhm_kms", "contrast", "snr", "bis"):
        a = d[k].astype(float)
        stats.append(
            dict(
                quantity=k,
                median_five=a[d.jan5_9].median(),
                median_rest=a[~d.jan5_9].median(),
                rank_correlation=spearmanr(d.rv_ms.astype(float), a)[0],
            )
        )
    save("results/j0844_profiles.csv", stats)
    field = read("input/j0844_ucs_resolved.csv")[0]
    assert (field["source_id"], field["source_id_secondary"]) == (A1, A2)
    print(
        "Resolved pair",
        field["separation"],
        "mas. No stellar HARPS velocities assigned to the faint source.",
    )


if __name__ == "__main__":
    quality()
    astrometry(series())
    gaia()
