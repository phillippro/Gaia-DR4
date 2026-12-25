"""Check G 196-3 slits and whether any spectral shifts are stable.

Differentiate coordinates in the archive, relative acquisition offsets,
detector traces, and the ability to measure velocities from those traces.
"""


import numpy as np
from astropy.time import Time
from scipy.ndimage import maximum_filter1d, median_filter
from scipy.optimize import least_squares

from atmosphere import C, Sky, fit_tau, model, pixels
from gh_extract import RED, frame, lamps
from hires_reduce import stripe
from hires_rv import TEMPLATE, filt, peak, uvrefs
from inventory import read, save
from orbits import JD, projected
from queries import catalog

BID = "824017070904063488"
AID = "824017070904063104"
KEY = {"A": AID, "B": BID}


def offset(x, y, xx, yy):
    return np.array([(x - xx) * np.cos(np.radians(yy)), y - yy]) * 3600.0


def geometry(meta):
    cat = catalog()
    out = []
    for r in meta:
        q = cat[KEY[r["host"]]]
        t = 2000.0 + (float(r["bjd_tdb"]) - 2451545.0) / 365.25 - float(q["ref_epoch"])
        dx, dy = (
            offset(float(r["ra"]), float(r["dec"]), float(q["ra"]), float(q["dec"]))
            - t * np.array([float(q[k]) for k in ["pmra", "pmdec"]]) / 1000.0
        )
        out.append(
            dict(
                key=r["key"],
                host=r["host"],
                night=r["night"],
                east=dx,
                north=dy,
                total=np.hypot(dx, dy),
            )
        )
    for r in out:
        if r["host"] == "A":
            continue
        stars = [a for a in out if a["night"] == r["night"] and a["host"] == "A"]
        if not stars:
            continue
        a = stars[-1]
        r.update(
            previous_primary=a["key"],
            relative_offset_error=np.hypot(r["east"] - a["east"], r["north"] - a["north"]),
        )
    save("results/gh_pointing.csv", out)


def profiles(meta):
    rows = np.arange(-15, 16)
    info = []
    spec = {}
    for n in RED:
        tr, flat, arc = lamps(n)
        for s in meta:
            if int(s["night"]) != n:
                continue
            tag = s["key"]
            im, h = frame(n, tag[-5:])
            planes = []
            profiles = []
            for j, y in enumerate(tr):
                f = stripe(flat, y, rows)
                z = stripe(im, y, rows)
                sky = np.median(z[[0, 1, 2, -1, -2, -3]], axis=0)
                blaze = np.median(f, axis=0)
                work = (z - sky) * np.median(blaze) / np.maximum(f, 40.0)
                ok = (blaze > 0.60 * median_filter(blaze, 65)) & (
                    np.min(f[10:21], axis=0) > 0.65 * blaze
                )
                prof = np.nanmedian(work[:, ok], axis=1)
                profiles.append(prof)
                planes.append((work, f, sky, ok))
            prof = np.median(profiles[-6:], axis=0)
            ampl = prof.max()

            def fit(x):
                y, w, h, b = x
                return h * np.exp(-0.5 * ((rows - y) / w) ** 2) + b

            sol = least_squares(
                lambda x: (fit(x) - prof) / ampl,
                [rows[prof.argmax()], 1.5, ampl, 0.0],
                bounds=([-13.0, 0.5, 0.3 * ampl, -ampl], [13.0, 7.0, 2 * ampl, ampl]),
                loss="soft_l1",
                f_scale=0.04,
            )
            cen, width, height, bg = sol.x
            shape = fit(sol.x) - bg
            shape /= shape.sum()
            info.append(
                dict(
                    key=tag,
                    host=s["host"],
                    night=n,
                    center=cen,
                    sigma=width,
                    fwhm=2.35482 * width,
                    amplitude=height,
                    bg=bg,
                    fit_rms=np.mean(sol.fun ** 2) ** 0.5,
                    near_edge=abs(cen) + 2.5 * width > 14.0,
                )
            )
            print(tag, *[round(x, 2) for x in sol.x], flush=True)
            blocks = []
            for work, f, sky, ok in planes:
                # Estimate noise from the unilluminated wings. Use a single
                # measured profile across orders as a faint-source check.
                off = abs(rows - cen) > max(4.0, 2.75 * width)
                sig = np.maximum(1.4826 * np.median(abs(work[off]), axis=0), 3.0)
                good = ok & (sig < np.median(sig) * 4.0)
                p = shape[:, None]
                wt = good[None, :] / (sig[None, :] ** 2 + 0.6 * np.maximum(work, 0.0))
                for _ in range(3):
                    den = (wt * p * p).sum(axis=0)
                    y = (wt * p * work).sum(axis=0) / den.clip(1.0e-9)
                    err = den.clip(1.0e-9) ** -0.5
                    res = work - p * y
                    wt *= abs(res) < 5.0 * np.sqrt(sig[None, :] ** 2 + np.abs(p * y))
                good &= err < 4.0 * np.median(err)
                blocks.append(np.stack([y, err, good]))
            spec[tag] = np.stack(blocks)
    save("results/gh_profiles.csv", info)
    np.savez_compressed("scratch/gh_empirical.npz", **spec)
    return spec


def zero(meta, data, sky):
    fits = []
    scores = []
    for r in meta:
        key = r["key"]
        q = []
        for j, (w, y, e, ok) in enumerate(data[key]):
            log = dict(
                key=key,
                order=int(r["base_order"]) - j,
                wavelength=np.mean(w),
                host=r["host"],
                accepted=False,
            )
            fits.append(log)
            x = pixels(y, e, ok < 0.5, smooth=40.0, edge=10)
            if x is None:
                continue
            f, ee, g, sn = x
            log.update(snr=sn)
            out = fit_tau(
                w / 10.0,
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
            if out is None:
                continue
            b, se, w0, T, deriv, rms = out
            sd = np.std(T[g])
            ok = bool(sd > 0.034 and se[0] < 1.0 and abs(b[0]) < 12.0 and sn > 2.0)
            log.update(shift=b[0], se=se[0], sd=sd, width=b[-1], accepted=ok)
            if ok:
                q.append(b[0])
        sel = np.array([d["snr"] for d in fits if d["key"] == key and "snr" in d])
        scores.append(
            dict(
                key=key,
                host=r["host"],
                segments=len(sel),
                median_snr=np.median(sel) if len(sel) else 0.0,
                n_zero=len(q),
                shift=np.median(q) if q else 0.0,
                scatter=np.std(q) if q else None,
                secure=len(q) >= 2 and np.std(q) < 1.0,
            )
        )
    save("results/gh_atmosphere.csv", fits)
    save("results/gh_zero.csv", scores)
    return {r["key"]: r for r in scores}


def shift(tags, wv, spec, zp, sky):
    refs = {k: v for k, v in uvrefs().items() if k in TEMPLATE}
    v = np.arange(-130.0, 131.0)
    trans = model(sky.a, sky.h, 1.8, 3.0, 3.55)[:, 0]
    trans /= maximum_filter1d(trans, size=801).clip(0.10)
    out = []
    for s in tags:
        tag = s["key"]
        for label, sigma, cut in [
            ("main", 4.0, 0.965),
            ("broad", 7.0, 0.965),
            ("strict", 4.0, 0.985),
            ("adaptive", 4.0, 0.965),
        ]:
            for ref, (gr, bc) in refs.items():
                uw, uf, ok = gr[sigma]
                vel = v + float(s["bc_kms"]) + zp[tag]["shift"] - bc
                mat = []
                for j, (w, *rest) in enumerate(wv[tag]):
                    if w[0] < 6600.0 or w[-1] > 9400.0:
                        continue
                    y, e, g = rest[:3] if label == "adaptive" else spec[tag][j]
                    if g.sum() < 240:
                        continue
                    y0, yok = filt(w, y, e, g > 0.5, sigma)
                    m = np.flatnonzero(yok & (np.interp(w / 10.0, sky.a[:, 0], trans) > cut))
                    m = m[(m > 9) & (m < len(y) - 10) & (abs(m - 553) > 5)]
                    if len(m) < 90:
                        continue
                    t = C * np.log(w[m, None] / uw[0]) - v[None, :]
                    i = t.astype(int)
                    good = np.all(ok[i] & ok[i + 1], axis=1)
                    good &= np.all(
                        np.interp(
                            w[m, None] * np.exp(-v[None, abs(vel) < 80.0] / C) / 10.0,
                            sky.a[:, 0],
                            trans,
                        )
                        > cut,
                        axis=1,
                    )
                    if good.sum() < 85:
                        continue
                    ix = i[good]
                    a = uf[ix] + (t[good] - ix) * (uf[ix + 1] - uf[ix])
                    b = y0[m[good]]
                    if b.std() <= 0 or np.any(a.std(axis=0) <= 0):
                        continue
                    score = (
                        ((a - a.mean(axis=0)) / a.std(axis=0)).T
                        @ ((b - b.mean()) / b.std())
                        / np.sqrt(len(b))
                    )
                    mat.append(score)
                if len(mat) < 3:
                    continue
                mat = np.array(mat)
                a = mat.sum(axis=0)
                V = peak(vel, a)
                if not np.isfinite(V):
                    continue
                far = abs(vel - V) > 45.0
                significance = (a.max() - np.median(a[far])) / a[far].std()
                leave = [peak(vel, a - row) for row in mat]
                out.append(
                    dict(
                        key=tag,
                        host=s["host"],
                        style=label,
                        reference=ref,
                        available_zero=zp[tag]["secure"],
                        apparent_kms=V,
                        order_count=len(mat),
                        contrast=significance,
                        delete_error=np.std(leave) * np.sqrt(len(mat) - 1),
                        min_kms=np.min(leave),
                        max_kms=np.max(leave),
                    )
                )
    save("results/gh_peaks.csv", out)
    summary = []
    for tag, stats in zp.items():
        sel = [r for r in out if r["key"] == tag and r["style"] == "main"]
        valid = (
            bool(stats["secure"])
            and len(sel) == 3
            and all(r["contrast"] > 7.0 and r["delete_error"] < 2.0 for r in sel)
        )
        rv = [r["apparent_kms"] for r in sel]
        summary.append(
            dict(
                **stats,
                templates=len(sel),
                min_contrast=min([r["contrast"] for r in sel], default=None),
                span_template=np.ptp(rv) if rv else "",
                rv_kms=np.median(rv) if valid and np.ptp(rv) < 3.0 else ""
            )
        )
    save("results/gh_validation.csv", summary)


def tests(meta):
    out = []
    rows = [r for r in meta if r["host"] == "B"]
    t = Time([float(x["bjd_tdb"]) for x in rows], scale="tdb", format="jd").tcb.jd - JD
    for r in read("input/joint_shapes.csv"):
        if r["source_id"] != BID:
            continue
        a = np.array([float(r[k]) for k in "AFBG"])
        v, K = projected(a, t, *[float(r[k]) for k in ["grid_day", "ecc", "phase", "parallax_mas"]])
        out.append(
            dict(
                source_id=BID,
                period_d=r["grid_day"],
                window=r["window"],
                K_kms=K,
                predicted_1998_change=abs(v[1] - v[0]),
                predicted_three_span=np.ptp(v),
                baseline=np.ptp(t),
            )
        )
    save("results/gh_test.csv", out)


def main():
    meta = read("results/gh_stars.csv")
    geometry(meta)
    tests(meta)
    a = profiles(meta)
    w = dict(np.load("scratch/gh_spectra.npz"))
    data = {k: np.concatenate([w[k][:, :1], v], axis=1) for k, v in a.items()}
    sky = Sky("o")
    z = zero(meta, data, sky)
    shift(meta, w, a, z, sky)


if __name__ == "__main__":
    main()
