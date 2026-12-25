"""Measure relative offsets without fitting to an orbital prediction.

A shared elliptical Moffat describes the two PSFs. Initialise Bb from
the strongest residual of a single-star fit, without using a position angle.
Compare fitting the flux ratio with imposing the King et al. I-band ratio.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

from fors_field import COLS
from fors_stamps import OBJECT
from inventory import read, save

Y, X = np.mgrid[-OBJECT : OBJECT + 1, -OBJECT : OBJECT + 1]
R = np.hypot(X, Y)


def ratio():
    lines = [r.split() for r in Path("raw/fors_king.tsv").read_text().splitlines()]
    ids = [r for r in lines if len(r) > 4 and r[1] == "I" and r[0].isdigit()]
    assert len(ids) == 1
    return 1.0 / float(ids[0][2])


def intensity(q, x, y):
    ax, ay, dx, dy, height, flux, w, h, rho, beta, b0, b1, b2 = q

    def core(u, v):
        a = u / w
        b = v / h
        return (1 + a * a + b * b + 2 * rho * a * b) ** (-beta)

    psf = core(x - ax, y - ay) + flux * core(x - ax - dx, y - ay - dy)
    return b0 + b1 * x + b2 * y + height * psf


def optimize(initial, stamp, noise, mask, free):
    x, y = X[mask], Y[mask]
    z = stamp[mask]
    v = noise ** 2 + np.maximum(z, 0.0) / 0.8
    scatter = np.sqrt(v)
    low = np.array(
        [-3.0, -3.0, -12.0, -12.0, 40.0, 0.015, 0.9, 0.9, -0.65, 1.25, -2.0e4, -300.0, -300.0]
    )
    high = np.array(
        [3.0, 3.0, 12.0, 12.0, 1.0e5, 0.72, 23.0, 23.0, 0.65, 10.0, 2.0e4, 300.0, 300.0]
    )
    params = np.asarray(initial, dtype=float).copy()
    free = np.asarray(free)

    def update(p):
        params[free] = p
        return (z - intensity(params, x, y)) / scatter

    start = np.minimum(high[free] - 0.0001, np.maximum(low[free] + 0.0001, params[free]))
    fit = least_squares(
        update,
        start,
        loss="soft_l1",
        f_scale=2.0,
        bounds=(low[free], high[free]),
        x_scale="jac",
        max_nfev=82,
        ftol=1.0e-8,
        gtol=1.0e-8,
    )
    shift = update(fit.x)
    v = np.linalg.pinv(fit.jac.T @ fit.jac, rcond=1.0e-12)
    cov = np.zeros((13, 13))
    cov[np.ix_(free, free)] = v
    return params, fit.success, cov, 2 * fit.cost, np.median(abs(shift)) * 1.4826


def seeing(params):
    w, h, rot, beta = params[6:10]
    Q = np.array([[1 / w ** 2, rot / (w * h)], [rot / (w * h), 1 / h ** 2]])
    ecc = np.linalg.eigvalsh(Q)
    fwhm = 2 * np.sqrt((2 ** (1 / beta) - 1.0) / ecc)
    return fwhm


def measure(frame, stamp, plate):
    k = frame["key"]
    out = dict(
        key=k, date=frame["date"], product=frame["product"], mjd=frame["mjd"], use=False, reason=""
    )
    median = np.median(stamp[(R > 19) & (R < 29)])
    sigma = max(3.0, 1.4826 * np.median(abs(stamp[(R > 19) & (R < 29)].astype(float) - median)))
    z = stamp - median
    peak = z[R < 3].max()
    if peak < 100 or peak + median > 50000 or not plate.get("ee"):
        out["reason"] = "invalid brightness or calibration"
        return out
    mask = (R < 15.0) & (stamp > 0) & (stamp < 54000)
    q = np.array([0.0, 0.0, 0.0, 0.0, peak, 0.0, 4.0, 4.0, 0.0, 3.0, 0.0, 0.0, 0.0])
    first, ok, _, cost0, _ = optimize(q, z, sigma, mask, [0, 1, 4, 6, 7, 8, 9, 10, 11, 12])
    resid = gaussian_filter(z - intensity(first, X, Y), 1.0)
    d = np.hypot(X - first[0], Y - first[1])
    resid[(d < 3.6) | (d > 10)] = -1.0e6
    iy, ix = np.unravel_index(resid.argmax(), resid.shape)
    seed = first.copy()
    seed[2:4] = np.array([X[iy, ix], Y[iy, ix]]) - first[:2]
    seed[5] = 0.20
    final, success, v, cost, scale = optimize(seed, z, sigma, mask, range(13))
    seed = final.copy()
    seed[5] = ratio()
    fixed, okf, w, costf, _ = optimize(seed, z, sigma, mask, [i for i in range(13) if i != 5])
    wing, okwa, _, _, _ = optimize(final, z, sigma, mask & (R < 10.5), range(13))
    A = np.array([float(plate[s]) for s in COLS]).reshape(2, 2)
    u = A @ final[2:4]
    uf = A @ fixed[2:4]
    uw = A @ wing[2:4]
    cov = A @ v[2:4, 2:4] @ A.T * max(1.0, scale) ** 2
    se = np.sqrt(np.linalg.eigvalsh(cov).max())
    plate_se = np.linalg.norm(final[2:4]) * float(plate["sigma"])
    fwhm = seeing(final)
    shift_ratio = np.linalg.norm(uf - u)
    shift_wings = np.linalg.norm(uw - u)
    pa = np.deg2rad(
        float(frame["parang_start"])
        + ((float(frame["parang_end"]) - float(frame["parang_start"]) + 180.0) % 360.0 - 180.0)
        / 2.0
    )
    zenith = np.array([np.sin(pa), np.cos(pa)])
    cross = np.array([np.cos(pa), -np.sin(pa)])
    reasons = []
    if not (ok and success and okf and okwa):
        reasons.append("optimizer")
    if plate["usable"] != "True":
        reasons.append("plate")
    if cost0 - cost < 64.0 or se > 20.0 or se <= 0.0:
        reasons.append("weak secondary")
    if not 0.105 < final[5] < 0.35:
        reasons.append("flux ratio")
    if not 460.0 < np.linalg.norm(u) < 1200.0:
        reasons.append("separation")
    if max(fwhm) > 7.3 or min(fwhm) < 2.0 or max(fwhm) / min(fwhm) > 1.48:
        reasons.append("width")
    if scale > 2.5 or cost / mask.sum() > 6.0:
        reasons.append("image residuals")
    if shift_ratio > 22.0 or shift_wings > 12.0:
        reasons.append("profile sensitivity")
    out.update(
        use=not reasons,
        reason=" | ".join(reasons),
        sky=median,
        noise=sigma,
        peak=peak,
        contrast=final[5],
        ratio_reference=seed[5],
        sn=peak / sigma,
        seed_x=X[iy, ix],
        seed_y=Y[iy, ix],
        fwhm_mas=np.mean(fwhm) * float(plate["scale"]),
        shape=max(fwhm) / min(fwhm),
        width_check=np.linalg.norm(u) / (np.mean(fwhm) * float(plate["scale"])),
        gain=cost0 - cost,
        cost=cost / mask.sum(),
        scatter=scale,
        ratio_cost=costf - cost,
        east=u[0],
        north=u[1],
        sep=np.linalg.norm(u),
        pa=np.rad2deg(np.arctan2(*u)) % 360.0,
        fixed_east=uf[0],
        fixed_north=uf[1],
        wing_east=uw[0],
        wing_north=uw[1],
        ratio_shift=shift_ratio,
        wing_shift=shift_wings,
        formal=se,
        plate_se=plate_se,
        cov_ee=cov[0, 0],
        cov_nn=cov[1, 1],
        cov_en=cov[0, 1],
        zenith_pa=np.rad2deg(pa),
        zenith=zenith @ u,
        cross=cross @ u,
        **{f"p{i}": v for i, v in enumerate(final)},
    )
    return out


def run(pilot=False):
    root = Path("scratch" if pilot else "input")
    target = Path("scratch" if pilot else "results")
    frames = read(root / "fors_frames.csv")
    shots = np.load(root / "fors_windows.npz")["target"]
    plates = {r["key"]: r for r in read(target / "fors_plates.csv")}
    assert len(frames) == len(shots) == len(plates)
    out = []
    for r, a in zip(frames, shots):
        z = measure(r, a, plates[r["key"]])
        out.append(z)
        print(
            r["key"],
            np.round(
                [
                    z.get(k, 0.0)
                    for k in (
                        "sep",
                        "pa",
                        "formal",
                        "contrast",
                        "fwhm_mas",
                        "ratio_shift",
                        "wing_shift",
                    )
                ],
                2,
            ),
            z["reason"],
            flush=True,
        )
    save(target / "fors_pair.csv", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", action="store_true")
    run(ap.parse_args().pilot)
