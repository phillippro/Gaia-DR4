"""Independent measurement of the separation vector from sky-subtracted stamps."""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from scipy.optimize import least_squares

from inventory import read, save


def mad(x):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x)))


def centroid(img, cx, cy, err, rad=10, shape="moffat"):
    px, py = int(round(cx)), int(round(cy))
    cut = img[py - rad : py + rad + 1, px - rad : px + rad + 1]
    gy, gx = np.indices(cut.shape) - rad
    z = cut - np.nanmedian(cut)
    x, y = gx.ravel(), gy.ravel()
    scale = max(np.nanmax(gaussian_filter(z, 1.0)), err)

    def residual(b):
        u, v, r, F, k, m, n = b
        d = ((x - u) ** 2 + (y - v) ** 2) / r ** 2
        psf = (1 + d / 4.0) ** (-2.0) if shape == "moffat" else np.exp(-0.5 * d)
        return (k + m * x + n * y + F * psf - z.ravel()) / err

    fit = least_squares(
        residual,
        [cx - px, cy - py, 2.0, scale, 0.0, 0.0, 0.0],
        bounds=(
            [-5, -5, 0.65, 0.0, -np.inf, -np.inf, -np.inf],
            [5, 5, 10.0, np.inf, np.inf, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=2.0,
        max_nfev=60,
    )
    u, v, r, F, k, m, n = fit.x
    return np.array([u + px, v + py]), r, F


def registered(cut):
    a = cut.astype(float)
    a = np.nan_to_num(a - np.nanmedian(a))
    sm = median_filter(a, 3)
    noise = max(1.0e-6, mad(a - sm))
    # Reject narrow outliers. Use only a local background for the center.
    bad = abs(a - sm) > np.maximum(7.0 * noise, abs(sm) * 1.4)
    a[bad] = sm[bad]
    dim = len(a) // 2
    p, r, amp = centroid(a, dim, dim, noise)
    foo = centroid(a, dim, dim, noise, shape="gauss")[0]
    gx = np.arange(-dim, dim + 1)
    yy, xx = np.meshgrid(gx, gx, indexing="ij")
    aligned = map_coordinates(a, [yy + p[1], xx + p[0]], order=3)
    return (
        aligned,
        dict(
            dx=p[0] - dim,
            dy=p[1] - dim,
            width=r,
            amp=amp,
            noise=noise,
            quality=amp / noise,
            gauss_error=np.linalg.norm(p - foo),
            cosmics=int(bad.sum()),
        ),
    )


def combine(images, method="weighted"):
    a = np.stack([i for i, r in images])
    h = np.array([max(1.0e-4, r["noise"]) for _, r in images])
    peak = np.array([max(r["amp"], r["noise"]) for _, r in images])
    norm = a / peak[:, None, None]
    if method == "median":
        z = np.median(norm, axis=0)
    else:
        wt = peak / h
        wt = np.minimum(wt, np.median(wt) * 1.75) ** 2
        z = np.average(norm, weights=wt, axis=0)
        if len(images) >= 5:
            ref = np.median(norm, axis=0)
            scatter = 1.4826 * np.median(abs(norm - ref), axis=0)
            lim = 5.0 * np.maximum(scatter, (h / peak)[:, None, None])
            use = abs(norm - ref) <= lim
            z = np.sum(norm * wt[:, None, None] * use, axis=0) / np.maximum(
                (wt[:, None, None] * use).sum(axis=0), 0.0001
            )
    return z


def matched(z, sep, small=2.0, large=9.0, inner=0.48, outer=2.9):
    """Use a single full annulus, measuring the noise at the peak radius."""
    n = len(z) // 2
    y, x = np.indices(z.shape) - n
    r = np.hypot(x, y)
    b = (r * sep > inner * 1000.0) & (r * sep < min(outer * 1000.0, (n - 22) * sep))
    f = gaussian_filter(z, small) - gaussian_filter(z, large)
    # Robust radial background for the primary halo.
    ib = r.astype(int)
    k = np.argsort(ib.ravel(), kind="stable")
    cuts = np.flatnonzero(np.diff(ib.ravel()[k])) + 1
    bg = np.array([np.median(j) for j in np.split(f.ravel()[k], cuts)])
    f = f - bg[ib]
    i, j = np.unravel_index(np.where(b, f, -np.inf).argmax(), z.shape)
    rx = r[i, j]
    away = np.hypot(x - x[i, j], y - y[i, j]) > 15.0
    rms = max(1.0e-8, mad(f[away & (abs(r - rx) < 8.0)]))
    second = f[b & away].max()
    return j, i, f[i, j] / rms, f[i, j] / max(second, 1.0e-7), f


def psf_shift(z, cx, cy, err, rad=11, reference=None):
    # Fit the primary profile plus a local sloping background to the companion.
    n = len(z) // 2
    ix, iy = round(cx), round(cy)
    gy, gx = np.indices((2 * rad + 1, 2 * rad + 1)) - rad
    target = z[iy + gy, ix + gx]
    if reference is None:
        reference = z
    unit = reference[n - 2 * rad : n + 2 * rad + 1, n - 2 * rad : n + 2 * rad + 1]

    def model(p):
        a, b, dx, dy, u, v = p
        psf = map_coordinates(unit, [gy + rad * 2 - dy, gx + rad * 2 - dx], order=3)
        return (psf * a + b + u * gx + v * gy - target).ravel() / err

    res = least_squares(
        model,
        [0.03, 0.0, cx - ix, cy - iy, 0.0, 0.0],
        bounds=(
            [0.0, -np.inf, -5.0, -5.0, -np.inf, -np.inf],
            [0.7, np.inf, 5.0, 5.0, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=2.0,
        max_nfev=65,
    )
    return res.x[2:4] + [ix, iy], res.x[0]


def wcs(q):
    return np.array([[float(q[k]) for k in ("ee", "en")], [float(q[k]) for k in ("ne", "nn")]])


def check(group, images, method="weighted", point=None):
    z = combine(images, method)
    pix = float(group[0]["pix"])
    n = len(z) // 2
    j, i, snr, ratio, F = matched(z, pix)
    candidate = np.array([j, i], float)
    x, y = candidate if point is None else point + n
    err = max(mad(z[10 : n // 2, 10:-10]), mad(z[n + n // 2 : -10, 10:-10]), 1.0e-6)
    b, flux = psf_shift(z, x, y, err)
    A = centroid(z, n, n, err)[0]
    bm = centroid(z, x, y, err)[0]
    bg = centroid(z, x, y, err, shape="gauss")[0]
    offset = b - n
    sky = wcs(group[0]) @ offset
    pa = np.rad2deg(np.arctan2(sky[0], sky[1])) % 360.0
    row = dict(
        n=len(group),
        centroid=method,
        pix=pix,
        candidate_x=j - n,
        candidate_y=i - n,
        snr=snr,
        contrast=ratio,
        dx=offset[0],
        dy=offset[1],
        ratio=flux,
        sep=np.linalg.norm(sky),
        pa=pa,
        east=sky[0],
        north=sky[1],
        offset_peak=pix * np.linalg.norm(b - candidate),
        moffat_x=bm[0] - A[0],
        moffat_y=bm[1] - A[1],
        gauss_x=bg[0] - A[0],
        gauss_y=bg[1] - A[1],
        moffat_diff=pix * np.linalg.norm(bm - A - offset),
        gauss_diff=pix * np.linalg.norm(bg - A - offset),
    )
    return row, z, F


def process(group, store):
    measurements = []
    data = []
    valid = []
    if group[0]["instrument"] == "ERIS":
        offsets = np.zeros(len(group))
    else:
        centre = np.array(
            [[float(r["cx"]) - float(r["offx"]), float(r["cy"]) - float(r["offy"])] for r in group]
        )
        offsets = np.linalg.norm(centre - np.median(centre, axis=0), axis=1)
    for r, off in zip(group, offsets):
        a, p = registered(store[r["key"]])
        usable = off < 10.0 and p["quality"] >= 10 and p["gauss_error"] < 1.5
        measurements.append(dict(key=r["key"], offset_px=off, accepted=usable, **p))
        if usable:
            valid.append(r)
            data.append((a, p))
    group = valid
    if len(group) < 2:
        raise ValueError("Insufficient usable stamps")
    row, z, f = check(group, data)
    key = group[0]["date"]
    out = [dict(date=key, set="all", **row)]
    print(
        key,
        "main",
        *[round(row[k], 3) for k in "sep pa snr contrast moffat_diff gauss_diff ratio".split()],
        flush=True
    )
    for tag, ids, how in [
        ("median", list(range(len(data))), "median"),
        ("first", list(range(len(data) // 2)), "weighted"),
        ("second", list(range(len(data) // 2, len(data))), "weighted"),
    ]:
        if not ids:
            continue
        test, _, _ = check(
            [group[j] for j in ids],
            [data[j] for j in ids],
            how,
            point=np.array([row["dx"], row["dy"]]),
        )
        out.append(dict(date=key, set=tag, **test))
        print(
            key,
            tag,
            *[round(test[k], 2) for k in "sep pa snr offset_peak ratio".split()],
            flush=True
        )
    for item in out:
        item.update(
            band=group[0]["band"],
            instrument=group[0]["instrument"],
            program=group[0]["program"],
            mjd=np.mean([float(r["mjd"]) + float(r["exp_s"]) / 172800.0 for r in group]),
            files="|".join(q["product"] for q in group),
            exposures=sum(int(q["used"]) for q in group),
        )
    return out, measurements, z, f


def test_stacks():
    for p in sorted(Path("scratch").glob("scr_*_stamps.csv")):
        if p.name == "scr_20230609_J_stamps.csv":
            continue
        if (
            p.with_suffix(".measure.csv").exists()
            and "band" in read(p.with_suffix(".measure.csv"))[0]
        ):
            continue
        with np.load(p.with_suffix(".npz")) as z:
            group = read(p)
            q, m, a, f = process(group, z)
            save(p.with_suffix(".measure.csv"), q)
            save(p.with_suffix(".quality.csv"), m)
            np.savez_compressed(p.with_suffix(".quick.npz"), image=a, filtered=f)


def epoch(rows):
    a, d, b, c = rows
    assert [x["set"] for x in rows] == ["all", "median", "first", "second"]
    pos = lambda k: np.array([float(k[j]) for j in ("east", "north")])
    spread = np.linalg.norm(pos(b) - pos(c))
    med_shift = np.linalg.norm(pos(a) - pos(d))
    control = a["date"] == "2006-05-02"
    split = max(float(r["offset_peak"]) for r in [b, c])
    err = max(
        4.0,
        float(a["moffat_diff"]),
        float(a["gauss_diff"]),
        0.5 * med_shift,
        0.5 * spread,
        40.0 / float(a["snr"]),
    )
    reason = []
    if float(a["snr"]) < 8:
        reason.append("low SNR")
    if float(a["contrast"]) < 1.2:
        reason.append("ambiguous peak")
    if split > 30.0 or spread > 22.0:
        reason.append("inconsistent halves")
    if med_shift > 20.0:
        reason.append("stack sensitivity")
    if err > 15.0:
        reason.append("unstable centroid")
    rho = float(a["sep"])
    eris = a["instrument"] == "ERIS"
    common_scale = 0.007 if eris else 0.005
    common_pa = 0.65 if eris else 0.6
    rs = np.hypot(err, 0.002 * rho)
    ts = np.hypot(err, np.deg2rad(0.20) * rho)
    sr = np.hypot(rs, common_scale * rho)
    st = np.hypot(ts, np.deg2rad(common_pa) * rho)
    x, y = pos(a) / rho
    return dict(
        **a,
        half_diff=spread,
        median_diff=med_shift,
        peak_diff=split,
        centroid_mas=err,
        independent_radial_mas=rs,
        independent_transverse_mas=ts,
        global_scale=common_scale,
        global_north_deg=common_pa,
        radial_mas=sr,
        transverse_mas=st,
        se=np.hypot(sr * x, st * y),
        sn=np.hypot(sr * y, st * x),
        cov=(sr ** 2 - st ** 2) * x * y,
        control=control,
        passed=not reason,
        reason=", ".join(reason)
    )


def select(all_sets):
    data = [epoch(all_sets[i : i + 4]) for i in range(0, len(all_sets), 4)]
    used = set()
    for r in sorted(data, key=lambda r: (r["date"], r["band"] != "J")):
        r["adopt"] = bool(r["passed"] and not r["control"] and r["date"] not in used)
        if r["adopt"]:
            used.add(r["date"])
    return data


def main():
    from collections import defaultdict

    groups = defaultdict(list)
    for r in read("input/scr_products.csv"):
        groups[r["date"], r["band"]].append(r)
    all_sets = []
    qualities = []
    panels = {}
    with np.load("input/scr_stamps.npz") as store:
        for (day, band), group in sorted(groups.items()):
            tests, meta, z, f = process(group, store)
            all_sets += tests
            qualities += meta
            k = day.replace("-", "") + "_" + band
            panels[k] = z.astype("f4")
            panels[k + "_matched"] = f.astype("f4")
    epochs = select(all_sets)
    save("results/scr_quality.csv", qualities)
    save("results/scr_sets.csv", all_sets)
    save("results/scr_epochs.csv", epochs)
    np.savez_compressed("scratch/scr_panels.npz", **panels)
    for r in epochs:
        print(
            r["date"],
            r["band"],
            r["adopt"],
            round(float(r["sep"]), 1),
            round(float(r["pa"]), 3),
            r["reason"],
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    if ap.parse_args().test:
        test_stacks()
    else:
        main()
