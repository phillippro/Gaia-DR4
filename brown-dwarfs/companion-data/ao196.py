"""K_s image check on G 196-3 B with pre-2015 narrow-camera NIRC2 frames.

The contrast experiment uses real images and *simulated* copies of their
own point-spread function. It calibrates image sensitivity at known
positions, not the mass, luminosity, or probability of a companion.
"""
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from scipy.optimize import least_squares
from scipy.stats import norm, t

from ground_input import candidates, getframe
from inventory import read, save, sha
from orbits import MJ, YR

SCALE = 9.952
R = 110


def profile(img, x, y):
    im = img[y - 10 : y + 11, x - 10 : x + 11]
    yy, xx = np.indices(im.shape) - 10.0
    mx = np.max(im)

    def res(v):
        x0, y0, wx, wy, amp, floor = v
        a = 1.0 + (2.0 ** 0.4 - 1.0) * 4 * (((xx - x0) / wx) ** 2 + ((yy - y0) / wy) ** 2)
        return (im / mx - amp * a ** (-2.5) - floor).ravel()

    fit = least_squares(
        res,
        [0.0, 0.0, 5.0, 5.0, 1.0, 0.02],
        loss="soft_l1",
        f_scale=0.025,
        bounds=([-3.0, -3.0, 2.0, 2.0, 0.2, -0.2], [3.0, 3.0, 15.0, 15.0, 1.5, 0.4]),
    )
    a, b, c, d, e, f = fit.x
    return x + a, y + b, c, d, mx * e


def extract():
    a = sorted(Path("scratch").glob("g196ao_*fits"))
    assert len(a) == 10
    obs = []
    frames = []
    for path in a:
        h, image = getframe(path)
        assert h["CAMNAME"] == "narrow"
        x, y, s = candidates(image, "ao")[0]
        koaid = json.loads(Path("queries/" + path.stem + ".json").read_text())["koaid"]
        row = dict(
            koaid=koaid,
            path=str(path),
            sha256=sha(path),
            start=h["DATE-OBS"],
            angle=h["ROTPOSN"],
            seconds=h["ITIME"] * h["COADDS"],
            ix=x,
            iy=y,
            raw_max=np.max(image[y - 6 : y + 7, x - 6 : x + 7]),
            sn=s,
        )
        obs.append(row)
        frames.append(image / row["seconds"])
    yy, xx = np.indices((2 * R + 1, 2 * R + 1)) - R
    stack = []
    for i, (r, image) in enumerate(zip(obs, frames)):
        # Reference sky from the other dithers, masking their on-target halos.
        pool = []
        for j, t0 in enumerate(obs):
            if t0["seconds"] != 30 or np.hypot(t0["ix"] - r["ix"], t0["iy"] - r["iy"]) < 180:
                continue
            pool.append(frames[j])
        sky = np.median(np.stack(pool), axis=0)
        arr = image - sky
        smooth = median_filter(arr, 3)
        noise = 1.4826 * np.median(abs(arr - smooth))
        bad = abs(arr - smooth) > 10.0 * noise + 0.72 * np.maximum(smooth, 0.0)
        y, x = np.indices(arr.shape)
        bad &= np.hypot(x - r["ix"], y - r["iy"]) > 4.0
        arr = np.where(bad, smooth, arr)
        xc, yc, fx, fy, amp = profile(arr, r["ix"], r["iy"])
        r.update(
            x=xc, y=yc, fwhm_x=fx, fwhm_y=fy, peak=amp, background_mad=noise, sky_dithers=len(pool)
        )
        print(r["koaid"], xc, yc, fx, fy, amp)
        assert xc > R + 1 and yc > R + 1 and xc + R + 1 < arr.shape[1] and yc + R + 1 < arr.shape[0]
        stack.append(map_coordinates(arr, [yy + yc, xx + xc], order=3) / amp)
    save("input/g196_ao.csv", obs)
    np.savez_compressed("input/g196_ao.npz", data=np.asarray(stack, dtype="f4"))


def annular(s, r, theta):
    return map_coordinates(
        s, [R + r * np.cos(theta), R + r * np.sin(theta)], order=1, mode="constant"
    )


def maps(images, fwhm):
    # Analytic response of a linear unsharp mask to translated empirical
    # PSF copies. Apply no angular differential imaging to a fixed-angle test.
    stack = np.median(images, axis=0)
    z = gaussian_filter(stack, fwhm / 2.355) - gaussian_filter(stack, 1.7 * fwhm)
    z /= z[R, R]
    return stack, z


def measure():
    meta = read("input/g196_ao.csv")
    im = np.load("input/g196_ao.npz")["data"].astype(float)
    width = np.array([np.sqrt(float(r["fwhm_x"]) * float(r["fwhm_y"])) for r in meta])
    fwhm = np.median(width)
    plx = float(
        next(r for r in read("input/search.csv") if r["name"] == "G 196-3 B")["search_parallax_mas"]
    )
    ap = []
    for total in [25.0, 25.0 + 13.0, 50.0]:
        rel = ((228.46 / YR) ** 2 * total / MJ) ** (1.0 / 3.0) * plx
        ap.append(
            dict(
                total_mj=total,
                plx_mas=plx,
                period_d=228.46,
                rel_axis_mas=rel,
                rel_axis_px=rel / SCALE,
                fwhm_mas=fwhm * SCALE,
                n_frames=len(meta),
            )
        )
    save("results/g196_ao_scale.csv", ap)
    summary = []
    test = []
    for group, sel in [
        ("all", np.arange(len(im))),
        ("30 s", np.arange(1, len(im))),
        ("sharpest five", np.argsort(width)[:5]),
    ]:
        data = im[sel]
        native, z = maps(data, fwhm)
        if group == "all":
            np.savez_compressed("results/g196_ao_maps.npz", native=native, response=z)
        # One aperture per FWHM. At each trial position use other apertures on
        # this annulus as the noise reference, excluding its two neighbors.
        for rad in [8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 75, 90]:
            m = int(np.floor(2 * np.pi * rad / fwhm))
            if m < 8:
                continue
            theta = np.arange(96) * 2.0 * np.pi / 96
            angles = theta[:, None] + np.arange(m)[None, :] * 2.0 * np.pi / m
            val = annular(z, rad, angles)
            # Unit-flux injections operate in the combined image, with the
            # same PSF and linear filter, fixed center. Include light leaked
            # into the comparison apertures by extended PSF wings.
            yy = R + rad * (np.cos(angles) - np.cos(theta)[:, None])
            xx = R + rad * (np.sin(angles) - np.sin(theta)[:, None])
            unit = map_coordinates(z, [yy, xx], order=1, mode="constant")
            keep = np.arange(2, m - 1)
            crit = t.isf(norm.sf(5), len(keep) - 1)

            def score(image):
                out = image[:, keep]
                return (image[:, 0] - out.mean(1)) / (
                    out.std(1, ddof=1) * np.sqrt(1.0 + 1.0 / len(keep))
                )

            base = score(val)
            idx = base.argmax()
            grid = np.arange(0.0, 13.01, 0.10)
            recovery = np.array(
                [(score(val + unit * 10.0 ** (-dm / 2.5)) > crit).mean() for dm in grid]
            )
            for dm, p in zip(grid, recovery):
                test.append(
                    dict(
                        set=group,
                        radius_px=rad,
                        delta_Ks=round(dm, 2),
                        positions=len(theta),
                        fraction=p,
                    )
                )
            limit = grid[recovery >= 0.95]
            summary.append(
                dict(
                    set=group,
                    radius_px=rad,
                    sep_mas=rad * SCALE,
                    projected_au=rad * SCALE / plx,
                    fwhm_mas=fwhm * SCALE,
                    reference_apertures=len(keep),
                    n_angles=len(theta),
                    threshold=crit,
                    max_t=base[idx],
                    detector_deg=np.rad2deg(theta[idx]),
                    crossed=base[idx] > crit,
                    dm95=round(limit[-1], 2) if len(limit) else "",
                    fraction_at_0mag=recovery[0],
                )
            )
    save("results/g196_ao.csv", summary)
    save("results/g196_ao_trials.csv", test)


if __name__ == "__main__":
    import sys

    if "--extract" in sys.argv:
        extract()
    measure()
