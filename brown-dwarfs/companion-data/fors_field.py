"""Local image scale and rotation for relative Ba/Bb measurements in FORS2 data.

Fit a two-dimensional astrometric transform using Gaia reference stars.
Propagate Gaia proper motions and parallaxes separately in DR3 and DR4.
The brown dwarfs themselves never enter the plate estimation.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from fors_stamps import BA, FIELD, RAD, sphere, tangent
from inventory import read, save

Y, X = np.mgrid[-FIELD : FIELD + 1, -FIELD : FIELD + 1]
D = np.hypot(X, Y)
COLS = ("ee", "en", "ne", "nn")


def centroids(data):
    """Weighted centroids of single stars. Keep the selection independent of sky residuals."""
    m = len(data)
    peak = np.max(data[:, D < 5], axis=1)
    ring = data[:, (D > 12) & (D < 17)]
    sky = np.median(ring, axis=1)
    noise = 1.4826 * np.median(abs(ring - sky[:, None]), axis=1).clip(2)
    raw = data.astype(float) - sky[:, None, None]
    value = np.maximum(raw, -4 * noise[:, None, None])
    xy = np.zeros((m, 2))
    width = 3.4
    for _ in range(8):
        x = X - xy[:, 0, None, None]
        y = Y - xy[:, 1, None, None]
        w = np.exp(-0.5 * (x * x + y * y) / width ** 2) * value
        den = w.sum(axis=(1, 2)).clip(1.0)
        xy = np.stack([(w * arr).sum(axis=(1, 2)) / den for arr in (X, Y)], axis=1).clip(-6.0, 6.0)
    cov = np.stack([(w * arr).sum(axis=(1, 2)) / den for arr in (x * x, y * y, x * y)])
    xx, yy, xycov = cov
    diag = np.hypot(xx - yy, 2 * xycov)
    sig = np.sqrt(np.maximum(0.0, (xx + yy) / 2))
    asym = diag / (xx + yy).clip(0.001)
    sn = (peak - sky) / noise
    mask = (
        (peak < 49000)
        & (sn > 10.0)
        & (sig > 0.85)
        & (sig < 3.65)
        & (asym < 0.35)
        & (np.linalg.norm(xy, axis=1) < 2.6)
    )
    return mask, xy, sky, sn, sig, asym


def positions(frame, refs):
    earth = np.array([float(frame[k]) for k in ["earth_x", "earth_y", "earth_z"]])
    year = float(frame["year"])
    dr4, v = sphere(4, year, earth)
    dr3, u = sphere(3, year, earth)
    cat = {r["source_id"]: i for i, r in enumerate(dr4)}
    ids = np.array([cat[q["source_id"]] for q in refs])
    angle = v[cat[BA]]
    ra, dec = np.rad2deg([np.arctan2(angle[1], angle[0]), np.arcsin(angle[2])])
    x4 = tangent(v[ids], ra, dec)
    dist, idx = cKDTree(u).query(v[ids])
    match = dist * RAD < 300.0
    x3 = tangent(u[idx], ra, dec)

    def usable(r):
        return (
            0.0 < float(r["ruwe"] or 10) < 1.6
            and float(r["pmra_error"]) < 2.0
            and float(r["pmdec_error"]) < 2.0
        )

    return (
        (x4, np.array([usable(dr4[i]) for i in ids])),
        (x3, match & np.array([usable(dr3[i]) for i in idx])),
    )


def transform(xy, sky, mask, order=2):
    x, y = xy.T / 1000.0
    basis = [np.ones(len(x)), x, y]
    if order >= 2:
        basis += [x * x, x * y, y * y]
    if order == 3:
        basis += [x ** 3, x * x * y, x * y * y, y ** 3]
    A = np.column_stack(basis)
    use = mask.copy()
    # Fit the vector displacement. Clip one direction only in sky norm to
    # avoid a preference for any position angle or a particular target orbit.
    for k in range(6):
        if np.sum(use) < A.shape[1] + 5:
            return None
        B = np.linalg.lstsq(A[use], sky[use], rcond=None)[0]
        dist = np.linalg.norm(A @ B - sky, axis=1)
        threshold = max(28.0, 3.0 * np.median(dist[use]))
        keep = use & (dist < threshold)
        if np.array_equal(use, keep):
            break
        use = keep
    if np.sum(use) < A.shape[1] + 5:
        return None
    F = A[use]
    B = np.linalg.lstsq(F, sky[use], rcond=None)[0]
    E = A @ B - sky
    # Exact leave-one-reference-out perturbations of the local Jacobian.
    V = np.linalg.pinv(F)
    hat = (F * V.T).sum(axis=1)
    loo = V[1:3].T[:, None, :] * E[use, :, None] / (1.0 - hat[:, None, None]).clip(0.001) / 1000.0
    loss = np.sqrt(np.sum((E[use] / (1.0 - hat[:, None]).clip(0.001)) ** 2, axis=1))
    err = np.sqrt(np.sum((loo - loo.mean(axis=0)) ** 2) * (len(F) - 1.0) / len(F))
    return dict(
        A=B[1:3].T / 1000.0,
        res=E,
        mask=use,
        scatter=np.median(np.linalg.norm(E[use], axis=1)),
        loo=np.median(loss),
        jack=err,
    )


def distance(m, q):
    return np.linalg.norm(m - q, ord=2)


def solve(frame, refs, cut):
    base = np.array([float(frame["x"]), float(frame["y"])])
    xy = np.array([[float(r["x"]), float(r["y"])] for r in refs])
    ok, shift, sky, sn, spread, asym = centroids(cut)
    xy = xy + shift - base
    (x4, m4), (x3, m3) = positions(frame, refs)
    solutions = [
        transform(xy, a, ok & m, o)
        for a, m, o in [(x4, m4, 2), (x3, m3, 2), (x4, m4, 1), (x4, m4, 3)]
    ]
    result = dict(
        key=frame["key"], date=frame["date"], n=len(cut), n_psf=int(sum(ok)), n_fit=0, usable=False
    )
    stars = []
    base = solutions[0]
    for j, r in enumerate(refs):
        a = dict(
            **r,
            sky=sky[j],
            sn=sn[j],
            width=spread[j],
            shape=asym[j],
            shift_x=shift[j, 0],
            shift_y=shift[j, 1],
            psf_ok=ok[j],
            gaia4_ok=m4[j],
            gaia3_ok=m3[j],
            used=False
        )
        if base:
            a.update(used=base["mask"][j], res_e=base["res"][j, 0], res_n=base["res"][j, 1])
        stars.append(a)
    if not base:
        return result, stars
    A = base["A"]
    sc = np.sqrt(abs(np.linalg.det(A)))
    diffs = []
    for tag, sol in zip(["", "dr3_", "linear_", "cubic_"], solutions):
        if sol is None:
            continue
        b = sol["A"]
        for k, val in zip(COLS, b.ravel()):
            result[tag + k] = val
        if tag:
            u = distance(A, b)
            result[tag + "change"] = u
            diffs.append(u)
    # Adopt the largest of jackknife uncertainty, alternative solutions and
    # 0.1 percent of the scale. Use detector displacement to convert to mas.
    se = max(base["jack"], 0.001 * sc, *diffs)
    result.update(
        n_fit=int(base["mask"].sum()),
        scale=sc,
        angle=np.rad2deg(np.arctan2(A[0, 1], A[1, 1])),
        scatter=base["scatter"],
        cross_validation=base["loo"],
        jack=base["jack"],
        sigma=se,
        usable=base["mask"].sum() >= 14
        and abs(sc - 126.0) < 2.0
        and base["loo"] < 180
        and se < 0.9
        and np.linalg.det(A) < 0.0,
    )
    return result, stars


def run(pilot):
    root = Path("scratch" if pilot else "input")
    target = Path("scratch" if pilot else "results")
    allrefs = read(root / "fors_stars.csv")
    img = read(root / "fors_frames.csv")
    data = np.load(root / "fors_windows.npz")["stars"]
    plots = []
    ids = []
    k = 0
    for r in img:
        n = int(r["n_ref"])
        assert all(q["key"] == r["key"] for q in allrefs[k : k + n])
        p, v = solve(r, allrefs[k : k + n], data[k : k + n])
        plots.append(p)
        ids += v
        k += n
        print(
            r["key"],
            p["n_fit"],
            p["usable"],
            np.round([p.get(g, -1.0) for g in ("scale", "angle", "cross_validation", "sigma")], 3),
            flush=True,
        )
        if not pilot:
            assert p["n_fit"] > 0
    assert len(allrefs) == len(data) == k
    save(target / "fors_plates.csv", plots)
    save(target / "fors_references.csv", ids)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args().pilot)
