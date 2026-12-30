"""Test annual projection, the invariant ellipse shape and two weak orbit directions.

Every published track in the frozen draw enters. All matrix calculations use
the Letter's visit weights. A separate AF4 test uses equal visit weights.
"""
from pathlib import Path
from itertools import groupby
import math
import sys
import numpy as np
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
TARGET = HERE / "results"
sys.path.insert(0, str(HERE.parent / "uniform"))
from select_stars import DATA, OUT, LABELS, read, index, save, dump
from projection import design
from reduce import vals

YEAR = 365.25
TAU = "2452378776434477184"
PERIODS = (YEAR, 385.2)
SQ = math.sqrt(0.5)


def solvem(X, y):
    fit, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank != X.shape[1]:
        raise ValueError("unexpected rank for observed scans")
    return y - X @ fit


def factors(t, X, P):
    a = 2 * np.pi * (t - t.mean()) / P
    return np.column_stack([X[:, :2] * np.cos(a[:, None]), X[:, :2] * np.sin(a[:, None])])


def modes(t, H, sig, P):
    """Compute weighted RMS fractions, normalized after position and proper motion.

    Orthonormalization makes this independent of coordinates in the four
    circular-orbit columns. Two directions keep their full norm. Compute
    the other two with a direct SVD rather than 1 minus a number close to 1.
    """
    X = H / sig[:, None]
    a = 1 / sig
    Y = factors(t, X, P)
    R = solvem(X[:, :4], np.column_stack([X[:, 4], a, Y]))
    A = np.linalg.qr(R[:, :2])[0]
    U = np.linalg.qr(R[:, 2:])[0]
    assert np.linalg.matrix_rank(R[:, 2:]) == 4
    v = np.linalg.svd(U - A @ (A.T @ U), compute_uv=False)
    assert np.max(abs(v[:2] - 1)) < 2.0e-10
    d = solvem(X, a)
    r = solvem(np.column_stack([X, Y]), a)
    f = 1 - r @ r / (d @ d)
    # Independently compare with sequential removal of parallax and offset.
    n = solvem(R[:, 2:], R[:, :2])
    g = solvem(n[:, :1], n[:, 1])
    assert abs(f - (1 - g @ g / (d @ d))) < 1.0e-10
    return [float(x) for x in (f, v[-1], v[-2])]


def signed_ci(v):
    a, b, f, g = [float(v[k + "_thiele_innes"]) for k in "abfg"]
    # East, north rows. Positive orbital angle increases from the first
    # epoch-plane axis to the second. Gaia uses AG - BF = alpha^2 cos(i).
    T = np.array([[b, g], [a, f]])
    sv = np.linalg.svd(T, compute_uv=False)
    ci = -(np.linalg.det(T) / sv[0] ** 2)
    assert abs(abs(ci) - sv[1] / sv[0]) < 1.0e-10
    plus, minus = np.hypot(a + g, b - f), np.hypot(a - g, b + f)
    assert abs((plus - minus) / (plus + minus) - ci) < 1.0e-9
    return ci


def ideal_test():
    """Test a rotation, arbitrary parallax amplitude, both signs and finite AC."""
    rng = np.random.default_rng(293905)
    ntrial = 6000
    beta = np.arcsin(rng.uniform(-1.0, 1.0, ntrial))
    phi = rng.uniform(-np.pi, np.pi, ntrial)
    n = np.stack([np.cos(beta), np.zeros_like(beta), np.sin(beta)], axis=-1)
    e = np.tile([0.0, 1.0, 0.0], (len(n), 1))
    h = np.cross(n, e)
    s = np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=-1)
    p = s - n * np.sum(n * s, axis=1)[:, None]
    q = np.cross(n, s)
    om = rng.uniform(-np.pi, np.pi, ntrial)
    z = np.cos(om[:, None]) * e + np.sin(om[:, None]) * h
    l = np.cross(z, n)
    rhs = np.sum(z * s, axis=1)
    err = max(np.max(abs(np.sum(q * l, axis=1) + rhs)), np.max(abs(np.sum(q * p, axis=1))))
    # Arbitrary small across-scan field coordinate and unit tangent basis.
    zeta = rng.uniform(-0.01, 0.01, ntrial)
    axis = np.cos(zeta[:, None]) * z + np.sin(zeta[:, None]) * n
    rhs2 = (np.sum(axis * s, axis=1) - np.sin(zeta) * np.sum(n * s, axis=1)) / np.cos(zeta)
    err = max(err, np.max(abs(np.sum(q * l, axis=1) + rhs2)))
    # 2x2 matrix of a*p + b*q maps cos and sin into east and north.
    a, b = rng.normal(size=(2, ntrial))
    sb = np.sin(beta)
    T = np.stack([b * sb, a, -a * sb, b], axis=1).reshape(-1, 2, 2)
    ci = -np.linalg.det(T) / np.linalg.svd(T, compute_uv=False)[:, 0] ** 2
    err = max(err, np.max(abs(ci + sb)))
    # A physical yearly time series with arbitrary epochs and a fixed aspect
    # angle. The admissible scans have |p| >= cos(xi).
    good = np.linalg.norm(p, axis=1) > 0.72
    a = p[good]
    norm = np.sum(a * a, axis=1)
    axis = SQ * (a / norm[:, None]) + q[good] * (np.sqrt(norm - SQ ** 2) / norm)[:, None]
    los = np.cross(axis, n[good])
    err = max(err, np.max(abs(np.sum(q[good] * los, axis=1) + SQ)))
    assert err < 1.0e-12
    return dict(draws=ntrial, max_identity_error=float(err))


def tau_compare():
    raw = list(read(DATA / (TAU + ".csv.gz")))
    t = vals(raw, "obs_time_tcb") / 8.64e13
    a = np.deg2rad(vals(raw, "scan_pos_angle"))
    f = np.array([float(x["parallax_factor_al"] or "nan") for x in raw])
    m = vals(raw, "used_by_agis_al") == 1
    usable = np.isfinite(t[:, 3] + a[:, 3] + f)
    kept = m.sum(1) >= 5
    assert (len(raw), usable.sum(), kept.sum(), m.sum()) == (79, 64, 59, 522)
    ans = {}
    for label, mask in [
        ("all_AF4", usable),
        ("used_AF4", kept),
        ("all9_AF4", m.sum(1) == 9),
        ("per_CCD", None),
    ]:
        if mask is None:
            x = t[m]
            angles = a[m]
            pf = np.broadcast_to(f[:, None], m.shape)[m]
        else:
            x = t[mask, 3]
            angles = a[mask, 3]
            pf = f[mask]
        d = (x - x.mean()) / YEAR
        u, v = np.sin(angles), np.cos(angles)
        X = np.array([u, v, u * d, v * d, pf]).T
        ans[label] = dict(
            n=len(d),
            span=float(np.ptp(x)),
            year=modes(x, X, np.ones(len(d)), YEAR),
            tau=modes(x, X, np.ones(len(d)), 385.2),
        )
    actual = design(list(read(OUT / "tau_visits.tsv")))
    ans["primary"] = dict(
        n=len(actual.t),
        span=float(np.ptp(actual.t)),
        year=modes(actual.t, actual.X, actual.sigma, YEAR),
        tau=modes(actual.t, actual.X, actual.sigma, 385.2),
    )
    for r in read(OUT / "tau_power.tsv"):
        P = float(r["period"])
        if P in PERIODS:
            z = ans["primary"]["year" if P == YEAR else "tau"]
            assert abs(float(r["power"]) - z[0]) < 1.0e-10
    return ans


def stats(rows):
    x = np.array([float(z["predicted_ci"]) for z in rows])
    y = np.array([float(z["ci"]) for z in rows])

    def statistic(u, v):
        if len(u) < 3 or min(np.ptp(u), np.ptp(v)) <= 0:
            return ""
        return float(spearmanr(u, v)[0])

    return dict(
        n=len(x),
        sense=int((x * y > 0).sum()),
        median_signed_distance=float(np.median(abs(x - y))),
        median_axial_distance=float(np.median(abs(abs(x) - abs(y)))),
        signed_rho=statistic(x, y),
        absolute_rho=statistic(abs(x), abs(y)),
        median_absolute_cosine=float(np.median([abs(float(z["C"])) for z in rows])),
    )


def run():
    TARGET.mkdir(exist_ok=True)
    ideal = ideal_test()
    tau = tau_compare()
    print("Ideal", ideal, "Tau", tau, flush=True)
    catalog = index(OUT / "roster.tsv")
    ref = index(OUT / "orbits.tsv")
    result = []
    assert len(ref) == 3123
    for sid, packet in groupby(read(DATA / "visits.tsv.gz"), lambda r: r["source_id"]):
        if sid not in ref:
            continue
        v = catalog[sid]
        r = ref[sid]
        g = design(list(packet))
        beta = float(v["ecl_lat"])
        ci = signed_ci(v)
        expectation = -np.sin(np.deg2rad(beta))
        s1, a, b = modes(g.t, g.X, g.sigma, YEAR)
        s2, c, d = modes(g.t, g.X, g.sigma, 385.2)
        assert abs(s1 - float(r["annual"])) < 1.0e-9 and abs(s2 - float(r["at385"])) < 1.0e-9
        result.append(
            dict(
                source_id=sid,
                band=r["band"],
                run=r["run"],
                G=r["G"],
                P=r["period"],
                interval=r["interval"],
                C=r["C"],
                Q=r["q"],
                ecl_lat=beta,
                ci=ci,
                predicted_ci=expectation,
                discrepancy=abs(ci - expectation),
                signed_match=int(ci * expectation > 0),
                f365=s1,
                weak1_365=a,
                weak2_365=b,
                f385=s2,
                weak1_385=c,
                weak2_385=d,
            )
        )
        if len(result) % 500 == 0:
            print("Annual geometry", len(result), flush=True)
    assert set(ref) == {x["source_id"] for x in result}
    save(TARGET / "geometry_stars.tsv", result)
    groups = []
    for run in ("supp", "main"):
        for key in LABELS + ["<4", "6+", "all"]:
            rows = [
                v
                for v in result
                if v["run"] == run
                and (
                    key == "all"
                    or key == v["band"]
                    or (key == "<4" and float(v["G"]) < 4)
                    or (key == "6+" and float(v["G"]) >= 6)
                )
            ]
            for it in ["year", "short", "long", "neighbors", "inner"]:
                s = [
                    v
                    for v in rows
                    if v["interval"] == it
                    or (it == "neighbors" and v["interval"] != "year")
                    or (it == "inner" and 345 <= float(v["P"]) < 385)
                ]
                if s:
                    groups.append(dict(run=run, group=key, interval=it, **stats(s)))
    save(TARGET / "inclinations.tsv", groups)

    def quant(k):
        return np.quantile([r[k] for r in result], [0.1, 0.5, 0.9]).tolist()

    data = {
        k: quant(k)
        for k in ["f365", "weak1_365", "weak2_365", "f385", "weak1_385", "weak2_385"]
    }
    print("Quantiles", data)
    print(
        "Bright",
        [v for v in groups if v["group"] == "<4" and v["interval"] in ("year", "neighbors")],
    )
    dump(TARGET / "geometry.json", dict(ideal=ideal, tau=tau, n=len(result), quantiles=data))


if __name__ == "__main__":
    run()
