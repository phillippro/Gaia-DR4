"""Compare the old HIRES orders against the UVES epochs on a common RV grid.

The dispersion is from the lamp. The zero point is checked against a
terrestrial spectrum. Absolute speeds have a larger uncertainty than the
differential tests, particularly with non-simultaneous standards.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d

from atmosphere import C, Sky, fit_tau, model, pixels
from hires_reduce import STAR
from inventory import read, save
from reduce_uv import ZERO
from spectra import TEMPLATE, readuv
from uv_repeat import filtered


def loaded():
    r = read("results/hires_stars.csv")
    with np.load("scratch/hires_spectra.npz") as f:
        x = f["wave"]
        a = f["star"]
    assert [s["key"] for s in r] == STAR
    return r, x, a


def earth():
    meta, wave, data = loaded()
    # A Paranal template is used for line positions only. Refit the
    # optical depths for dry gas and water for each Hawaiian exposure.
    sky = Sky("o")
    log = []
    for k, r, d in zip(STAR, meta, data):
        for j, (w, z) in enumerate(zip(wave / 10.0, d)):
            y, e, ok, ap, background, center, blaze = z
            if not ok.any() or not (55 - j) in [52, 51, 50, 49, 47, 46, 44, 43]:
                continue
            q = pixels(y, e, ok < 0.5, smooth=40.0, edge=9)
            if q is None:
                continue
            f, ee, g, sn = q
            sol = fit_tau(
                w,
                f,
                ee,
                g,
                sky,
                width=3.55,
                air=float(r["airmass"]),
                degree=0,
                inflate=0.095,
                niter=18,
            )
            if sol is None:
                continue
            b, se, corrected, T, deriv, rms = sol
            sd = np.std(T[g])
            accepted = bool(sd > 0.034 and se[0] < 1.0 and abs(b[0]) < 12.0 and sn > 2.0)
            log.append(
                dict(
                    key=k,
                    j=j,
                    order=55 - j,
                    wave=np.mean(w),
                    snr=sn,
                    depth_scatter=sd,
                    n=g.sum(),
                    airmass=r["airmass"],
                    shift=b[0],
                    shift_se=se[0],
                    dry=b[3],
                    wet=b[4],
                    width=b[5],
                    rms=rms,
                    accepted=accepted,
                )
            )
            print(
                k,
                55 - j,
                "s",
                round(sn, 1),
                round(sd, 3),
                "dv",
                round(b[0], 3),
                round(se[0], 2),
                accepted,
                flush=True,
            )
    save("results/hires_earth.csv", log)
    return log


def central(log):
    out = []
    for k in STAR:
        r = [s for s in log if s["key"] == k and str(s["accepted"]) == "True"]
        if not r:
            continue
        a = np.array([float(s["shift"]) for s in r])
        e = np.array([float(s["shift_se"]) for s in r])
        w = 1.0 / np.hypot(e, 0.25) ** 2
        v = np.median(a)
        for _ in range(6):
            iw = w / (1.0 + ((v - a) / 0.8) ** 2)
            v = np.average(a, weights=iw)
        z = np.array([int(s["order"]) for s in r])
        o = a[np.isin(z, [52, 47])]
        out.append(
            dict(
                key=k,
                n=len(a),
                shift=v,
                median=np.median(a),
                oxygen=np.mean(o) if len(o) else np.nan,
                scatter=np.sqrt(np.average((a - v) ** 2, weights=iw)),
                spread=np.ptp(a),
                se=1 / np.sqrt(iw.sum()),
            )
        )
    save("results/hires_zero.csv", out)
    return {r["key"]: r for r in out}


def uvrefs():
    # Treat same-object spectra as templates with arbitrary (zero) systemic
    # velocity. This makes their measured shift 1998 minus that UVES epoch.
    shift = {r["key"]: float(r["sky_dv"]) for r in read("results/uv_zeros.csv")}
    ctrl = {
        r["template"]: float(r["calib_shift"])
        for r in read("results/uves_night.csv")
        if r["variant"] == "default"
    }
    names = TEMPLATE + ["multiuv_koe_" + i for i in ("00", "01", "09", "12", "14", "15", "17")]
    out = {}
    for name in names:
        u, y = readuv(name, Path("raw", ("template_" if name in TEMPLATE else "") + name + ".fits"))
        grid = filtered(y)
        offset = u["bc_kms"] + shift[name]
        if name in TEMPLATE:
            offset -= ZERO[name] + ctrl[name]
        out[name] = (grid, offset)
    return out


def filt(w, y, e, ok, sig):
    def smooth(z):
        return gaussian_filter1d(z, 23.0)

    bg = smooth(y * ok) / smooth(ok.astype(float)).clip(0.05)
    near = smooth(ok.astype(float)) > 0.48
    e1 = smooth(e * ok) / smooth(ok.astype(float)).clip(0.05)
    z = (y - bg) / np.maximum(np.maximum(0.22 * abs(bg), e1), 1.0e-6)
    good = ok & (abs(z) < 5.0) & near
    z = gaussian_filter1d(np.where(good, z, 0.0), sig / 4.2)
    return z, good


def peak(v, c):
    j = c.argmax()
    if j < 4 or j >= len(v) - 4:
        return np.nan
    t = v[j - 3 : j + 4] - v[j]
    d, b, a = np.polyfit(t, c[j - 3 : j + 4], 2)
    return v[j] + np.clip(-b / min(2.0 * d, -1.0e-10), -2.0, 2.0)


def one(zero):
    # Earth and stellar lines are masked in the correct frames. Retain the
    # same support for every trial velocity of a given reference.
    meta, wave, allz = loaded()
    sky = Sky("o")
    trans = model(sky.a, sky.h, 1.8, 3.0, 3.55)[:, 0]
    # Remove broadband extinction before masking absorption lines. The
    # model continuum is not unity even in a clear optical interval.
    trans /= maximum_filter1d(trans, size=801).clip(0.1)
    rates = np.arange(-109.0, 110.0)
    templates = uvrefs()
    keepers = []
    corrs = []
    out = []
    for k, info, d in zip(STAR, meta, allz):
        if k not in zero:
            continue
        df = zero[k]
        bc = float(info["bc_kms"]) + df["shift"]
        for name, (ref, bc2) in templates.items():
            if name not in TEMPLATE and k != "target":
                continue
            for style, sig, cut in [
                ("main", 4.0, 0.965),
                ("narrow", 2.0, 0.965),
                ("wide", 7.0, 0.965),
                ("aperture", 4.0, 0.965),
                ("loose", 4.0, 0.90),
                ("strict", 4.0, 0.987),
            ]:
                if k != "target" and style != "main":
                    continue
                uw, uy, good = ref[sig]
                vel = bc - bc2 + rates
                present = (abs(vel) < 85.0) if name in TEMPLATE else (abs(vel) < 45.0)
                per = []
                for j, (w, z) in enumerate(zip(wave, d)):
                    if w[0] < 6660:
                        continue
                    y, e, ok, ap, back, center, blaze = z
                    if style == "aperture":
                        y = ap
                    y, ok = filt(w, y, e, ok > 0.5, sig)
                    mask = ok & (np.interp(w / 10.0, sky.a[:, 0], trans) > cut)
                    mask &= np.arange(len(w)) > 8
                    mask &= np.arange(len(w)) < len(w) - 8
                    # Avoid the strong CCD defect and interpolation artifacts near Na.
                    mask[549:558] = False
                    m = np.where(mask)[0]
                    if len(m) < 90:
                        continue
                    # A positive shift means HIRES redder than the UVES observation.
                    base = C * np.log(w[m] / uw[0])
                    ind = base[:, None] - rates[None, :]
                    ii = ind.astype("i4")
                    stable = np.all(good[ii] & good[ii + 1], axis=1)
                    stable &= np.all(
                        np.interp(
                            w[m, None] * np.exp(-rates[present][None, :] / C) / 10.0,
                            sky.a[:, 0],
                            trans,
                        )
                        > cut,
                        axis=1,
                    )
                    if stable.sum() < 85:
                        continue
                    ix = ii[stable]
                    a = uy[ix] + (ind[stable] - ix) * (uy[ix + 1] - uy[ix])
                    b = y[m[stable]]
                    if b.std() <= 0 or np.any(a.std(axis=0) <= 0):
                        continue
                    a = (a - a.mean(axis=0)) / a.std(axis=0)
                    b = (b - b.mean()) / b.std()
                    score = (a.T @ b) / np.sqrt(len(b))
                    value = peak(vel, score)
                    keepers.append(
                        dict(
                            key=k,
                            ref=name,
                            style=style,
                            order=55 - j,
                            n=len(b),
                            velocity=value,
                            height=score.max(),
                            index=len(corrs),
                            start=vel[0],
                        )
                    )
                    corrs.append(score)
                    per.append((55 - j, score))
                if not per:
                    continue
                for subset, condition in [
                    ("all", lambda m: True),
                    ("red", lambda m: m <= 45),
                    ("blue", lambda m: m > 45),
                    ("no edge", lambda m: 41 < m < 52),
                ]:
                    if style != "main" and subset != "all":
                        continue
                    mat = np.array([z for m, z in per if condition(m)])
                    if len(mat) < 2:
                        continue
                    z = mat.sum(axis=0)
                    v = peak(vel, z)
                    if not np.isfinite(v):
                        continue
                    far = np.abs(vel - v) > 38.0
                    c = (z.max() - np.median(z[far])) / z[far].std()
                    side = (z[far].max() - np.median(z[far])) / (z.max() - np.median(z[far]))
                    jack = [peak(vel, z - row) for row in mat]
                    out.append(
                        dict(
                            key=k,
                            ref=name,
                            style=style,
                            subset=subset,
                            orders=len(mat),
                            rv_kms=v,
                            contrast=c,
                            side=side,
                            omit_se=np.std(jack) * np.sqrt(len(jack) - 1),
                            vmin=min(jack),
                            vmax=max(jack),
                            sky_dv=df["shift"],
                            oxygen_test=v + df["oxygen"] - df["shift"],
                        )
                    )
                    if style == "main" and subset == "all":
                        print(
                            k,
                            name,
                            len(mat),
                            *[round(q, 3) for q in (v, c, side, out[-1]["omit_se"])],
                            flush=True
                        )
    assert len(
        [a for a in out if a["style"] == "main" and a["key"] == "target" and a["subset"] == "all"]
    ) == len(templates)
    save("results/hires_correlation.csv", keepers)
    save("results/hires_velocity.csv", out)
    np.savez_compressed("scratch/hires_cc.npz", ccf=np.array(corrs))


if __name__ == "__main__":
    rows = earth() if "--reuse" not in sys.argv else read("results/hires_earth.csv")
    one(central(rows))
