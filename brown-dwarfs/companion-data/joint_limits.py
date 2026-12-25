"""Pointwise limits with one physical 3D orbit shared by astrometry and RV.

Use independently measured RV nights only once, with the main reductions
and offsets of rv_bounds.py. Evaluate at specified periods. Eccentric cases
condition on periastron time as well. The fixed historical signal tests and
orbit-integrated comparisons remain separate experiments.
"""
from collections import defaultdict

import numpy as np
from astropy.time import Time
from scipy.linalg import block_diag
from scipy.stats import chi2

import luhman
from inventory import read, save
from orbit3d import H, bound
from orbit_bounds import orientations, support
from orbits import EPOCH, JD, KM, MJ, TAU, YR, alpha, calc_mass, ecc_anomaly
from pair import absolute
from rv_bounds import CASES, GJ, KO, LU_A, LU_B, MASS, B, preparation, table

LUS = (LU_A, LU_B)
ANGLE = orientations(96)
FACTOR = np.cos(0.5 * np.pi / 96) ** -2
GRID = [10.0, 20.0, 30.0, 60.0, 100.0, 180.0]


def load_rv():
    win = defaultdict(list)
    for r in table("rv_windows"):
        win[r["source_id"], r["instrument"], r["origin_key"]].append(
            (float(r["bjd_tdb"]), float(r["exposure_s"]))
        )
    lc = {r["night"]: float(r["binary_kms"]) for r in table("lcr_nights")}
    sets = defaultdict(list)
    for r in table("companion_rvs"):
        k = r["source_id"], r["instrument"], r["origin_key"]
        if k not in win:
            continue
        sid = k[0]
        sets[sid].append(
            dict(
                r,
                exposures=np.array(win[k]),
                value=float(r["rv_kms"]) - (lc[k[2]] if sid == LU_A else 0.0),
            )
        )
    assert {s: len(z) for s, z in sets.items()} == {B: 4, GJ: 6, KO: 7, LU_A: 11}
    assert sum(len(r["exposures"]) for z in sets.values() for r in z) == sum(map(len, win.values()))
    return sets


def clock(series, mode):
    meta, rows, _, proj, r, instant = preparation(series, mode)
    bins = []
    transform = []
    for i, u in enumerate(rows):
        obs = np.array([[float(u["epoch"]), 0.0]]) if instant else u["exposures"]
        bins.extend(obs)
        transform.extend([i] * len(obs))
    mid, duration = np.array(bins).T
    t = Time(mid, format="jd", scale="tdb").tcb.jd - JD
    widths = duration / 86400.0 * (1.0 + 1.550519768e-8)
    W = np.equal.outer(np.arange(len(rows)), transform).astype(float)
    W /= W.sum(axis=1, keepdims=True)
    return proj @ W, t, widths, r, meta


def plane(t, width, p, e, phase, velocity=False):
    """Eccentric plane positions or time derivatives, with rectangular exposures."""
    theta = TAU * (t / p + phase)
    if not e:
        cs = np.stack([np.cos(theta), np.sin(theta)], axis=1) * np.sinc(width[:, None] / p)
        if velocity:
            return cs[:, ::-1] * np.array([-1.0, 1.0]) * TAU / p
        return cs
    nodes, weights = np.polynomial.legendre.leggauss(8)
    tmid = t[:, None] + 0.5 * width[:, None] * nodes[None, :]
    an = ecc_anomaly(tmid / p + phase, e)
    u, v = np.cos(an), np.sin(an)
    f = np.sqrt(1.0 - e ** 2)
    if velocity:
        w = (TAU / p) / (1.0 - e * u)
        x, y = -v * w, f * u * w
    else:
        x, y = u - e, f * v
    return np.column_stack([x @ (0.5 * weights), y @ (0.5 * weights)])


def skies(sid, d, alternative):
    if sid in LUS:
        h = LUS.index(sid)
        mask = np.where(d["host"] == 2, 2 * h - 1, d["host"] == h).astype(float)
        P = d["P"]
        r = d["y"]
        image = d["host"] == 2
        count = int(image.sum())
        if alternative in ("HST drift", "omit HST"):
            # Residualize additional image terms after the original weighted fit.
            # Use only the nonzero singular space for saturated image offsets.
            if alternative == "omit HST":
                Z = P[:, image]
                count = 0
            else:
                t = (d["t"] - d["t"][image].mean()) / YR
                Z = P @ np.column_stack([d["u"] * t * image, d["v"] * t * image])
            U, s, _ = np.linalg.svd(Z, full_matrices=False)
            U = U[:, s > s.max() * 1.0e-9]
            P = P - U @ (U.T @ P)
            r = r - U @ (U.T @ r)
            if count == 0:
                assert np.max(abs(P[:, image])) < 1.0e-7
            else:
                assert U.shape[1] == 2
        if alternative == "inflate astrometry":
            P = P / 1.25
            r = r / 1.25
        return (
            P * mask,
            d["t"],
            d["width"],
            d["u"],
            d["v"],
            r,
            float(d["parallax"]),
            int((d["host"] == h).sum()),
            int((d["host"] == 1 - h).sum()),
            count,
        )
    group = "shared Gaia errors" == alternative
    unscaled = "original errors" == alternative
    data, x, idx = absolute(sid, rescale=not unscaled)
    n = len(data)
    t = data.day.to_numpy() - EPOCH
    sigma = data.sigma.to_numpy()
    corr = np.eye(n)
    if group:
        order = np.argsort(t)
        blocks = np.r_[0, np.cumsum(np.diff(t[order]) > 7.0)][np.argsort(order)]
        same = np.equal.outer(data.source_id.to_numpy(), data.source_id.to_numpy())
        corr = 0.5 * corr + 0.5 * (np.equal.outer(blocks, blocks) & same)
    W = np.linalg.inv(np.linalg.cholesky(corr)) / sigma
    v = np.linalg.qr(W @ x)[0]
    R = W - v @ (v.T @ W)
    r = R @ data.y.to_numpy()
    first = data.iloc[idx]
    plx = float(archived(sid)["parallax_mas"])
    if alternative == "fitted distance":
        plx = float(np.linalg.lstsq(W @ x, W @ data.y.to_numpy(), rcond=None)[0][4])
    return (
        R[:, idx],
        t[idx],
        np.zeros(len(idx)),
        first.u.to_numpy(),
        first.v.to_numpy(),
        r,
        plx,
        len(idx),
        n - len(idx),
        0,
    )


def archived(sid):
    (row,) = [
        a
        for a in read("input/joint_shapes.csv")
        if a["source_id"] == sid and a["window"] == "short"
    ]
    return row


def design(geom, rv, sid, p, e, phase):
    proj, t, width, u, v, r, plx, *_ = geom
    z = plane(t, width, p, e, phase)
    D = proj @ np.column_stack([u[:, None] * z, v[:, None] * z])
    W, t, dur, s, meta = rv
    # Luhman 16 spectra give A minus B. HST positions give B minus A.
    radial = W @ plane(t, dur, p, e, phase, True) * KM / plx * (-1.0 if sid == LU_B else 1.0)
    return D, r, radial, s


def convert(sid, p, x, plx):
    if sid in LUS:
        a = plx * (p / YR) ** (2.0 / 3.0) * (MASS[sid] / MJ) ** (1.0 / 3.0) / MASS[sid]
        return x / a if x / a <= MASS[sid] * 0.5 else ""
    if x > alpha(p, MASS[sid], MASS[sid], plx):
        return ""
    return calc_mass(p, x, MASS[sid], plx)


def solve(sid, variant, geom, rv, p, e, phase, label, identifier):
    plx, n, nref, nrel = geom[6:]
    D, r, R, s = design(geom, rv, sid, p, e, phase)
    X = block_diag(D, R)
    y = np.r_[r, s]
    center, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    assert rank == 6
    Q = X.T @ X
    # Four-coordinate sky-only and six-coordinate joint bounds are
    # distinct pointwise constructions. Neither is selected after fitting.
    co, _, low, sky = support(D, r, ANGLE, FACTOR)
    np.testing.assert_allclose(co, center[:4], atol=1.0e-8)
    a6 = np.sqrt(H / chi2.ppf(0.99, 4))
    b6, _, _, sky6 = support(D / a6, r / a6, ANGLE, FACTOR)
    np.testing.assert_allclose(co, b6, atol=1.0e-8)
    assert np.linalg.norm(co.reshape(2, 2), 2) <= sky
    envelope = bound(Q, center, sky6)
    upper = envelope.get("upper", "")
    if "witness" in envelope:
        assert envelope["witness"] < upper + 1.0e-6
    q = dict(
        id=identifier,
        target=CASES[sid][0],
        source_id=sid,
        setup=variant,
        selection=label,
        period=p,
        ecc=e,
        phase=phase,
        status=envelope["status"],
        n_source=n,
        n_reference=nref,
        n_relative=nrel,
        n_rv=rv[-1]["n"],
        plx=plx,
        host_mj=MASS[sid],
        fixed_total=sid in LUS,
        gain_sky=np.sum((D @ co) ** 2),
        gain_rv=np.sum((R @ center[4:]) ** 2),
        sky_upper_mas=sky,
        sky_six_mas=sky6,
        joint_upper_mas=upper,
        sky_upper_mj=convert(sid, p, sky, plx),
        joint_upper_mj=convert(sid, p, upper, plx) if upper else "",
        max_ratio=0.5 if sid in LUS else 1.0,
        condition=np.linalg.cond(X),
    )
    for field in ("sky", "joint"):
        q[field + "_within_mass_range"] = q[field + "_upper_mj"] != ""
    if "witness" in envelope:
        w = np.array([envelope[f"w{k}"] for k in range(6)])
        sini = np.linalg.norm(w[4:]) / envelope["witness"]
        q["witness_inclination_deg"] = np.rad2deg(np.arcsin(min(1.0, sini)))
        q["witness_K_kms"] = np.linalg.norm(w[4:]) * TAU * KM / (p * plx * np.sqrt(1.0 - e * e))
        q["witness_mj"] = convert(sid, p, envelope["witness"], plx)
        q["witness_sky_cost"] = np.sum((D @ (w[:4] - center[:4])) ** 2)
        q["witness_rv_cost"] = np.sum((R @ (w[4:] - center[4:])) ** 2)
        np.testing.assert_allclose(q["witness_sky_cost"] + q["witness_rv_cost"], H, rtol=1.0e-6)
    rec = dict(id=identifier, **envelope)
    rec.update({"c%d" % i: v for i, v in enumerate(center)})
    rec.update({"q%d%d" % (i, j): Q[i, j] for i in range(6) for j in range(i, 6)})
    return q, rec


def cases(sid):
    if sid in LUS:
        for p in [28.319891645631962, 46.166198313930146, 214.48]:
            yield p, 0.0, 0.0, "specified"
        return
    r = archived(sid)
    p = float(r["grid_day"])
    if sid == B:
        yield float(table("rv1510_fixed")[0]["period_d"]), 0.0, 0.0, "specified"
    yield p, 0.0, 0.0, "same period circular"
    yield p, float(r["ecc"]), float(r["phase"]), "Gaia shape"


def main():
    data = load_rv()
    _, l = luhman.load()
    rows = []
    checks = []
    stress = []
    for sid in (B, GJ, KO, LU_A, LU_B):
        extra = (
            ["free drift", "eight nights", "HST drift", "omit HST", "inflate astrometry"]
            if sid in LUS
            else ["shared Gaia errors", "original errors", "fitted distance"]
        )
        if sid == GJ:
            extra.append("candidate archive times")
        if sid in (B, KO):
            extra.append("one instrument")
        for trial in ["nominal", "extra noise"] + extra:
            geom = skies(sid, l, trial)
            rv = clock(data[LU_A if sid == LU_B else sid], trial)
            for p, e, phase, kind in [(p, 0.0, 0.0, "comparison") for p in GRID] + list(cases(sid)):
                row, rec = solve(sid, trial, geom, rv, p, e, phase, kind, len(rows))
                rows.append(row)
                checks.append(rec)
                if trial == "nominal":
                    print(
                        row["target"],
                        round(p, 3),
                        e,
                        np.round(
                            [row[k] or np.nan for k in ["sky_upper_mj", "joint_upper_mj"]]
                            + [rec.get("gap", -1.0)],
                            4,
                        ),
                        flush=True,
                    )
            if trial == "nominal":
                chosen = [30.0, 100.0]
                if sid in LUS:
                    chosen.append(214.48)
                elif sid == B:
                    chosen.append(float(table("rv1510_fixed")[0]["period_d"]))
                else:
                    chosen.append(float(archived(sid)["grid_day"]))
                for p in chosen:
                    for ecc in (0.3, 0.6):
                        group = []
                        for phase in np.arange(64) / 64.0:
                            row, rec = solve(
                                sid, trial, geom, rv, p, ecc, phase, "phase grid", len(rows)
                            )
                            rows.append(row)
                            checks.append(rec)
                            group.append(row)
                        ok = [a for a in group if a["status"] == "bounded"]
                        assert ok
                        worst = max(ok, key=lambda a: a["joint_upper_mas"])
                        coarse = max(
                            a["joint_upper_mas"] for a in ok if int(a["phase"] * 64) % 2 == 0
                        )
                        stress.append(
                            dict(
                                target=CASES[sid][0],
                                source_id=sid,
                                period=p,
                                ecc=ecc,
                                phases=len(group),
                                valid=len(ok),
                                worst_phase=worst["phase"],
                                witness_id=worst["id"],
                                joint_upper_mas=worst["joint_upper_mas"],
                                joint_upper_mj=worst["joint_upper_mj"],
                                fractional_change=1.0 - coarse / worst["joint_upper_mas"],
                            )
                        )
                        print(
                            "phase grid", CASES[sid][0], p, ecc, worst["joint_upper_mj"], flush=True
                        )
    save("results/joint_phase_grid.csv", stress)
    save("results/joint_limits.csv", rows)
    save("results/joint_certificates.csv", checks)
    print(
        "Cases",
        len(rows),
        "witnesses",
        sum("witness" in c for c in checks),
        "maximum relative gap",
        max(c.get("gap", -1.0) for c in checks),
        flush=True,
    )


if __name__ == "__main__":
    main()
