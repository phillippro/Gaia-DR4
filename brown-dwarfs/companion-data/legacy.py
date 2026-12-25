"""Assess telluric calibration of pre-upgrade CRIRES nod spectra.

Nominal wavelength grids come from the raw FITS headers. The atmospheric
fit independently searches a generous velocity range for each order. The
solutions can fail, particularly in spectral regions without telluric lines.
"""
from collections import defaultdict

import numpy as np
from scipy.ndimage import median_filter

from atmosphere import C, Sky, fit_tau, gfilter, model
from inventory import read, save


def normalize(y, e):
    mask = np.isfinite(y + e) & (e > 0)
    good = mask & (e < np.median(e[mask]) * 2.6)
    edges = 24
    good[:edges] = False
    good[-edges:] = False
    src = np.median(y[good])
    if src <= 0:
        return
    ok = good & (abs(y - median_filter(y, 5)) < 8.0 * e + src * 0.12)
    if ok.sum() < 330:
        return
    for _ in range(2):
        c = gfilter(np.where(ok, y, 0.0), 42.0) / np.maximum(0.02, gfilter(ok * 1.0, 42.0))
        c = np.maximum(c, src * 0.12)
        ok &= (c > src * 0.18) & (abs(y - c) < 5 * e + c * 0.85)
    if not ok.sum() > 320:
        return
    return np.where(ok, y / c, 1.0), np.where(ok, e / c, 10.0), ok


def average(items):
    f, err, m = np.transpose(np.array(items), (1, 0, 2))
    W = m / (err * err + 0.025 ** 2)
    for i in range(3):
        w = W.sum(0)
        good = w > 0
        u = (f * W).sum(0) / np.maximum(0.00001, w)
        u = np.where(good, u, 1.0)
        W *= abs(f - u) < np.hypot(err * 4.5, 0.20)
    return u, 1.0 / np.sqrt(w.clip(0.001)), w > max(1.0, np.percentile(w, 80) * 0.2)


def template_lock(w, f, e, valid, sky, air, width):
    a = sky.cut(w, 260.0)
    if len(a) < 100:
        return
    x = C * np.log(w / w[0])
    z = C * np.log(a[:, 0] / w[0])
    tau = model(a, sky.h, air, 2.8, width)[:, 0]
    high = lambda y: y - gfilter(y, 8.0, axis=0)
    weights = valid / np.hypot(e, 0.07) ** 2
    f0 = high(np.where(valid, f, 1.0))
    pat = high(tau)
    offsets = np.arange(-180.0, 180.1, 0.8)
    mat = np.interp(x[:, None] + offsets[None, :], z, pat)
    denom = np.sqrt(weights @ (mat * mat))
    v = mat.T @ (f0 * weights) / np.maximum(denom, 0.01)
    i = np.argmax(v)
    off = offsets[i]
    area = abs(offsets - off) > 20
    out = dict(
        init=off,
        coarse_score=v[i],
        coarse_snr=v[i] / max(0.01, np.std(v[area])),
        second=v[area].max(),
        gap=v[i] - v[area].max(),
        contrast=np.std(tau),
    )
    # A detrended wavelength law with a bounded curvature. Pre-shift the
    # input wavelengths to remove the dominant, header-dependent intercept.
    q = fit_tau(
        w * np.exp(off / C), f, e, valid, sky, width=width, air=air, niter=18, inflate=0.044
    )
    if q is None:
        return
    params, se, new, trans, dv, rms = q
    out.update(
        zero=off + params[0],
        slope=params[1],
        curve=params[2],
        dry=params[3],
        water=params[4],
        sig=params[5],
        se=se[0],
        slope_se=se[1],
        rms=rms,
    )
    return out, new, trans, dv


def grouped(which, alt=False, root="input"):
    if which == "indi":
        meta = read(root + "/indi_crires.csv")
        records = np.load(root + "/indi_spectra.npz")["spec"]
    else:
        meta = read(root + "/gcr_chips.csv")
        records = np.load(root + "/gcr_spectra.npz")["a"]
    assert len(meta) == len(records)
    keys = defaultdict(list)
    for i, r in enumerate(meta):
        if which == "indi":
            setting = float(r["lambda_nm"])
            for k in ["Ba", "Bb"]:
                keys[(str(round(setting, 3)), int(r["chip"]), k)].append(i)
        else:
            keys[(r["date"], int(r["chip"]), "GJ1048B")].append(i)
    for (key, m, comp), ix in sorted(keys.items()):
        mask = []
        use = []
        for i in ix:
            w = records[i, 0]
            if which == "indi":
                n = (1 if comp == "Ba" else 2) + (5 if alt else 0)
                flux = records[i, n]
                err = records[i, n + 2]
                if (
                    float(meta[i]["scatter"]) > 0.16
                    or abs(float(meta[i]["sep"]) - 10.5) > 2.0
                    or float(meta[i]["snr_b"]) < 1.7
                ):
                    continue
            else:
                flux, err = records[i, 1:]
            f = normalize(flux, err)
            if f is None:
                continue
            mask.append(f)
            use.append(i)
        if len(mask) < 2:
            continue
        modes = lambda n: np.mean([float(meta[i][n]) for i in use])
        berv = modes("bary_kms")
        air = modes("airmass")
        fields = dict(
            key=key,
            component=comp,
            chip=m,
            n=len(mask),
            airmass=air,
            bary_kms=berv,
            bjd_tdb=modes("bjd_tdb"),
            start_nm=w[0],
            end_nm=w[-1],
            setting=float(meta[ix[0]]["lambda_nm" if which == "indi" else "setting"]),
        )
        yield fields, w, mask, [meta[i] for i in use]


def locks(which, root="input"):
    sky = Sky("j")
    results = []
    data = {}
    for fields, w, items, meta in grouped(which, root=root):
        f, e, ok = average(items)
        r = template_lock(w, f, e, ok, sky, fields["airmass"], 2.55)
        if r is None:
            continue
        stats, wave, T, dv = r
        valid = stats["gap"] > 2.5 and stats["coarse_snr"] > 4.0 and stats["se"] < 0.9
        results.append(dict(**fields, snr=np.median(1.0 / e[ok]), **stats, lock=valid))
        key = fields["key"] + "_" + fields["component"] + "_" + str(fields["chip"])
        data[key] = np.stack([wave, f, e, ok, T, dv])
        print(
            key,
            fields["n"],
            *[
                round(stats[x], 2)
                for x in ["zero", "slope", "se", "coarse_score", "coarse_snr", "gap"]
            ],
            valid,
            flush=True
        )
    save(
        ("results" if root == "input" else "scratch") + "/" + which + "_old_calibration.csv",
        results,
    )
    np.savez_compressed("scratch/" + which + "_old_stack.npz", **data)
    return results, data


if __name__ == "__main__":
    for which in ["indi", "gj"]:
        locks(which)
