"""Measure B relative to A. Field-star plates exclude both components."""

from collections import defaultdict
from functools import lru_cache
from itertools import product

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from inventory import FOCUS, read, save

AL, TR = FOCUS[5], FOCUS[1]
PRIM = {AL: "4649547357748828672", TR: "6212595980928732032"}
RAD = np.pi / 180


def vals(rows, keys):
    return np.array([[float(x[k]) for k in keys.split()] for x in rows])


@lru_cache(None)
def refs(sid):
    r = read("raw/" + ("sofi" if sid == TR else "al") + "_ref.csv")
    a = {x["source_id"]: x for x in r}
    return [a[PRIM[sid]], a[sid]] + [
        x
        for x in r
        if x["source_id"] not in (PRIM[sid], sid)
        and all(x[k] for k in "pmra pmdec parallax ruwe".split())
        and float(x["ruwe"]) < 1.6
    ]


def basis(ra, dec):
    ra = ra * RAD
    dec = dec * RAD
    a, b, c, d = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    return np.stack(
        [
            np.stack([a * c, b * c, d], -1),
            np.stack([-b, a, a * 0], -1),
            np.stack([-a * d, -b * d, c], -1),
        ],
        -2,
    )


def predict(sid, mjd):
    ref = refs(sid)
    ra, dec, pm, qn, plx, yr = vals(ref, "ra dec pmra pmdec parallax ref_epoch").T
    t = Time(mjd, format="mjd", scale="utc")
    L = basis(ra, dec)
    earth = get_body_barycentric("earth", t.tdb).xyz.to_value("au")
    dirs = L[:, 0] + (
        (pm[:, None] * L[:, 1] + qn[:, None] * L[:, 2]) * (t.tdb.jyear - yr)[:, None]
        - earth * plx[:, None]
    ) * (RAD / 3600000.0)
    p = dirs @ L[0].T
    return p[:, 1:] / p[:, :1] * (3600.0 / RAD)


def patterns(inst, f):
    if inst != "sofi":
        yield vals([f], "cd11 cd12 cd21 cd22").reshape(2, 2) * 3600.0
    else:
        for flip, i, j in product([0, 1], [-1.0, 1.0], [-1.0, 1.0]):
            yield np.roll(np.diag([i, j]), flip, axis=0) * 0.288


def nearest(x, ref, tol):
    d, j = cKDTree(ref).query(x)
    ids = d.argsort()
    ids = ids[d[ids] < tol]
    first = np.unique(j[ids], return_index=True)[1]
    return ids[first], j[ids[first]]


def plate(z, mode="affine"):
    x, y = z.T
    a = [x, y, np.ones(len(z))]
    if mode == "quadratic":
        a.extend((x * x, x * y, y * y))
    return np.stack(a, 1)


def fitplate(z, ref, inst, f):
    """Vote for an initial registration. Fit an affine transform with iterative rematching."""
    w = dict(sofi=1.25, gmos=1.5, naco=0.47)[inst]
    tol = dict(sofi=0.09, gmos=0.07, naco=0.045)[inst]
    center = vals([f], "crpix1 crpix2")[0] - 1
    x = z - center
    # Reference coordinates in a tangent plane centered close to A.
    # Candidate centers confined to 70 arcsec (large camera) or 35 (S54).
    cut = np.linalg.norm(ref, axis=1) < dict(sofi=270, gmos=240, naco=75)[inst]
    sky = ref[cut]
    best = None
    for cd in patterns(inst, f):
        cam = x @ cd.T
        diff = (sky[None, :, :] - cam[:100, None, :]).reshape(-1, 2)
        diff = diff[np.all(abs(diff) < (40 if inst == "naco" else 70), axis=1)]
        if len(diff) < 1:
            continue
        tree = cKDTree(diff)
        n = tree.query_ball_point(diff, w, return_length=True)
        for k in np.argsort(-n)[:3]:
            offset = np.median(diff[tree.query_ball_point(diff[k], w)], axis=0)
            i, j = nearest(cam + offset, sky, w)
            score = len(i)
            if best is None or best[0] < score:
                best = score, np.vstack([cd.T, offset])
    if best is None or best[0] < 4:
        return
    num, B = best
    D = plate(x)
    for r in np.geomspace(w, tol, 9):
        i, j = nearest(D @ B, sky, r)
        if len(i) < 4:
            if inst == "naco" and len(i) >= 3:
                pass
            else:
                return
        B = np.linalg.lstsq(D[i], sky[j], rcond=None)[0]
    for _ in range(3):
        e = D[i] @ B - sky[j]
        sig = max(0.006, np.median(np.linalg.norm(e, axis=1)) * 0.85)
        keep = np.linalg.norm(e, axis=1) < 3.5 * sig
        if keep.sum() < 5:
            break
        i, j = i[keep], j[keep]
        B = np.linalg.lstsq(D[i], sky[j], rcond=None)[0]
    e = D[i] @ B - sky[j]
    err = np.sqrt((e ** 2).sum() / max(1, 2 * len(i) - 6))
    scale = np.linalg.svd(B[:2], compute_uv=False) * 1000.0
    return B, center, i, np.flatnonzero(cut)[j], err, scale


@lru_cache(None)
def distmaps():
    return np.array(
        [
            fits.getdata("raw/dist_" + dim + ".fits").astype(float)
            for dim in ("X", "Y", "Xerr_resid", "Yerr_resid")
        ]
    )


def nirc(p, f, correct=True):
    """Service et al. 2016. Position angle east of north. Approximate dry-air DAR."""
    maps = distmaps()
    dx, dy, sx, sy = np.array([map_coordinates(a, p[:, ::-1].T, order=1) for a in maps])
    pa = (float(f["rotation"]) - float(f["instangle"]) - 0.262) * RAD
    S = 0.009971 * np.array([[-np.cos(pa), np.sin(pa)], [np.sin(pa), np.cos(pa)]])
    q = p.copy()
    if correct:
        q += np.column_stack([dx, dy])
    delta = q @ S.T
    if correct:
        # Vacuum separations are larger than apparent along the zenith direction.
        par = float(f["parang"]) * RAD
        u = np.array([np.sin(par), np.cos(par)])
        refr = 1.75e-4
        delta = (1.0 + refr) * delta + np.outer(delta @ u, u) * refr * np.tan(
            (90 - float(f["alt"])) * RAD
        ) ** 2
    return delta[-1] - delta[0], np.hypot(sx, sy).sum() * 9.971


def sparse_naco(f, rows, ref):
    # The S54 field is too small for an independent affine solution. Use the
    # bright primary for translation and two other stars for scale/rotation.
    # No position of the secondary enters the coordinate transformation.
    if float(f["exptime_s"]) < 90:
        return
    xy = vals(rows, "x y")
    good = np.flatnonzero(
        (vals(rows, "sig_x sig_y").min(axis=1) > 2.0) & (vals(rows, "det_snr").ravel() > 4.0)
    )
    if len(good) < 3:
        return
    a = good[vals(rows, "det_snr")[good].ravel().argmax()]
    x = xy - xy[a]
    approx = x @ next(patterns("naco", f)).T
    d, k = cKDTree(approx[good]).query(ref[2:])
    ids = np.flatnonzero(d < 0.85) + 2
    i = good[k[ids - 2]]
    if len(i) < 2 or a in i or len(set(i)) != len(i):
        return
    for _ in range(4):
        # Reflection in RA is incorporated in a two-parameter similarity fit.
        z = -x[i, 0] + 1j * x[i, 1]
        targ = ref[ids, 0] + 1j * ref[ids, 1]
        coef = np.vdot(z, targ) / np.vdot(z, z).real
        ok = abs(z * coef - targ) < 0.25
        if ok.sum() < 2:
            return
        i, ids = i[ok], ids[ok]
    cd = np.array([[-coef.real, -coef.imag], [-coef.imag, coef.real]])
    err = np.sqrt(np.sum(abs(z * coef - targ) ** 2) / (2 * len(ids) - 2))
    return np.vstack([cd, [0.0, 0.0]]), xy[a], i, ids - 2, err, np.full(2, 1000 * abs(coef))


def solve(f, rows):
    frame = f["frame"]
    inst = f["instrument"]
    sid = TR if inst in ("sofi", "ao") else AL
    md = float(f["mjd"])
    ref = predict(sid, md)
    ref -= ref[0].copy()
    delta = ref[1]
    o = dict(
        frame=frame,
        source_id=sid,
        instrument=inst,
        band=f["band"],
        mjd=md,
        expected_e_mas=1000 * delta[0],
        expected_n_mas=1000 * delta[1],
        detected=len(rows),
        status="unregistered",
    )
    reg = []
    if len(rows) < 2:
        return o, reg
    xy = vals(rows, "x y")
    alt = vals(rows, "mx my")
    if inst == "ao":
        # The target is the brightest point source on A. Search for B among independently detected sources.
        a = np.argmax(vals(rows, "height").ravel())
        sep = np.array([nirc(xy[[a, i]], f)[0] for i in range(len(xy))])
        b = np.argmin(np.linalg.norm(sep - delta, axis=1))
        match = np.linalg.norm(sep[b] - delta)
        o.update(match_offset=match)
        if match > 0.25:
            o["status"] = "single / pair outside image or undetected"
            return o, reg
        ab = [a, b]
        t, unc = nirc(xy[ab], f)
        check = nirc(alt[ab], f)[0]
        uncal = nirc(xy[ab], f, False)[0]
        o.update(map_error_mas=unc, uncal_e_mas=1000 * uncal[0], uncal_n_mas=1000 * uncal[1])
    else:
        fit = sparse_naco(f, rows, ref) if inst == "naco" else fitplate(xy, ref[2:], inst, f)
        if fit is None:
            return o, reg
        B, c, i, j, err, scale = fit
        j = j + 2
        proj = plate(xy - c) @ B
        for k, l in zip(i, j):
            offset = (proj[k] - ref[l]) * 1000.0
            reg.append(
                dict(
                    frame=frame,
                    source_id=refs(sid)[l]["source_id"],
                    x=xy[k, 0],
                    y=xy[k, 1],
                    e=offset[0],
                    n=offset[1],
                )
            )
        idx = np.arange(len(proj))
        if inst == "naco":
            idx = idx[vals(rows, "sig_x sig_y").min(axis=1) > 2.0]
        diff, ab = cKDTree(proj[idx]).query(ref[:2])
        ab = idx[ab]
        o.update(
            nref=len(i),
            plate_rms_mas=1000 * err,
            scale_low=scale[1],
            scale_high=scale[0],
            diffA=diff[0],
            diffB=diff[1],
        )
        if diff.max() > 0.65:
            o["status"] = "component missing"
            return o, reg
        t = np.diff(proj[ab], axis=0)[0]
        check = np.diff(plate(alt[ab] - c) @ B, axis=0)[0]
        if len(i) > 15:
            z = plate(xy - c, "quadratic")
            b2 = np.linalg.lstsq(z[i], ref[j], rcond=None)[0]
            q = np.diff(z[ab] @ b2, axis=0)[0]
            o.update(
                quad_e_mas=1000 * q[0],
                quad_n_mas=1000 * q[1],
                quad_shift_mas=1000 * np.linalg.norm(q - t),
            )
        z = plate(xy - c)
        dx = np.diff(z[ab], axis=0)[0]
        lev = (
            (dx[:2] @ dx[:2]) / np.sum(z[i, :2] ** 2)
            if inst == "naco"
            else dx @ np.linalg.inv(z[i].T @ z[i]) @ dx
        )
        o.update(plate_contribution_mas=1000 * err * np.sqrt(lev))
    for no, label in zip(ab, ("A", "B")):
        r = rows[no]
        for name in (
            "x",
            "y",
            "peak_snr",
            "det_snr",
            "sig_x",
            "sig_y",
            "resid",
            "ncensored",
            "rate_max",
        ):
            o[label + "_" + name] = float(r[name])
    o.update(
        status="measured",
        e_mas=t[0] * 1000,
        n_mas=t[1] * 1000,
        rho_mas=np.linalg.norm(t) * 1000,
        theta_deg=np.arctan2(*t) / RAD % 360,
        de_mas=(t[0] - delta[0]) * 1000,
        dn_mas=(t[1] - delta[1]) * 1000,
        centroid_change_mas=np.linalg.norm(check - t) * 1000,
    )
    return o, reg


def main():
    frames = read("input/ground_frames.csv")
    stars = defaultdict(list)
    for r in read("input/ground_detections.csv"):
        stars[r["frame"]].append(r)
    values = []
    refs_used = []
    for f in frames:
        p, regs = solve(f, stars[f["frame"]])
        values.append(p)
        refs_used.extend(regs)
        print(
            p["frame"],
            p["status"],
            " ".join(
                k + "=%.3f" % p[k]
                for k in "nref plate_rms_mas diffA diffB match_offset de_mas dn_mas B_peak_snr centroid_change_mas".split()
                if k in p
            ),
        )
    save("results/ground.csv", values)
    save("results/registration.csv", refs_used)


if __name__ == "__main__":
    main()
