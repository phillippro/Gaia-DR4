"""Can the two isolated secondary CRIRES traces support a cross-band velocity?"""
import argparse
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.ndimage import gaussian_filter1d

from atmosphere import C, Sky
from inventory import read, save
from legacy import average, normalize, template_lock

RANGES = {"J": (1222.0, 1270.0), "H": (1556.0, 1610.0), "K": (2260.0, 2330.0)}


def band(r):
    return {"2007": "H", "2013": "J", "2012": "K"}[r["date"][:4]]


def prepare():
    from model_input import vacuum

    models = {}
    for t in [1300, 2200]:
        w, f = np.loadtxt("scratch/model_%d.txt" % t, unpack=True)
        for b, (lo, hi) in RANGES.items():
            used = (w >= 10.0 * lo) & (w <= 10.0 * hi) & np.isfinite(f)
            x, idx = np.unique(vacuum(w[used] / 10.0), return_index=True)
            models[b + str(t)] = np.stack([x, f[used][idx]])
            print(t, b, x.min(), x.max(), len(x), flush=True)
    np.savez_compressed("input/scr_bt.npz", **models)


@lru_cache(None)
def son(t):
    z = np.loadtxt("raw/sonora_%d.gz" % t, skiprows=2)[::-1]
    assert np.all(np.diff(z[:, 0]) > 0)
    return z[:, 0] * 1000.0, z[:, 1]


@lru_cache(None)
def template(t, b, sig):
    if t <= 1000:
        w, f = son(t)
        left, right = RANGES[b]
        use = (w > left) & (w < right)
        w, f = w[use], f[use]
    else:
        with np.load("input/scr_bt.npz") as data:
            w, f = data[b + str(t)]
    # Constant velocity sampling. High-pass the synthetic spectra as the data.
    x = C * np.log(w)
    step = 0.55
    new = np.arange(x.min(), x.max(), step)
    y = np.interp(new, x, f)
    y = gaussian_filter1d(y, sig / step)
    z = y / np.maximum(1.0e-30, gaussian_filter1d(y, 45.0 / step)) - 1.0
    return new, z


def bundles(meta, z):
    for day in sorted({a["date"] for a in meta}):
        for chip in sorted({a["chip"] for a in meta if a["date"] == day}):
            ix = [j for j, a in enumerate(meta) if a["date"] == day and a["chip"] == chip]
            b = band(meta[ix[0]])
            labels = [("A", 0, 1)]
            if b != "K":
                labels += [("B", 2, 3), ("B minus mirror", 5, 6)]
            for host, c, s in labels:
                for group in (
                    ["all", "A", "B"] if b != "K" and host != "B minus mirror" else ["all"]
                ):
                    use = []
                    norm = []
                    for j in ix:
                        a = meta[j]
                        if group != "all" and a["nod"] != group:
                            continue
                        q = normalize(z[j, c], z[j, s])
                        if q is None:
                            continue
                        use.append(j)
                        norm.append(q)
                    if not use:
                        continue

                    def avg(key):
                        return float(np.mean([float(meta[j][key]) for j in use]))

                    h = dict(
                        date=day,
                        band=b,
                        chip=int(chip),
                        component=host,
                        nod=group,
                        n=len(use),
                        bary=avg("bary"),
                        fwhm=avg("fwhm"),
                        trace_scatter=avg("trace_scatter"),
                        files="|".join(meta[j]["key"] for j in use),
                    )
                    w = np.linspace(avg("start_nm"), avg("end_nm"), z.shape[-1])
                    yield h, w, average(norm)


def calibrate():
    skies = {"H": Sky(), "J": Sky("j"), "K": Sky("k")}
    meta = read("results/scr_chips.csv")
    z = np.load("scratch/scr_spec.npz")["spectra"]
    locks = []
    out = []
    for h, w, (f, e, valid) in bundles(meta, z):
        if valid.sum() < 350:
            continue
        result = template_lock(
            w, f, e, valid, skies[h["band"]], 1.24, 1.7 if h["band"] == "H" else 2.1
        )
        if result is None:
            continue
        stats, new, trans, dv = result
        ok = bool(
            stats["gap"] > 2.5
            and stats["coarse_snr"] > 4.0
            and stats["se"] < 0.7
            and stats["rms"] < 0.22
        )
        obs = dict(**h, snr=np.median(1.0 / e[valid]), **stats, lock=ok)
        locks.append(obs)
        out.append(np.stack([new, f, e, valid, trans, dv]))
        if h["nod"] == "all":
            print(
                h["date"],
                h["chip"],
                h["component"],
                ok,
                *[
                    round(obs[k], 2)
                    for k in ("snr", "contrast", "coarse_snr", "gap", "zero", "se", "sig", "rms")
                ],
                flush=True
            )
    save("results/scr_locks.csv", locks)
    np.savez_compressed("scratch/scr_locks.npz", spec=np.stack(out))


V = np.arange(-170.0, 150.01, 0.5)


def detrend(spec, h, cut=0.8, leak=None):
    w, y, e, ok, t, d = spec
    x = C * np.log(w) + float(h["bary"])
    valid = (ok > 0.0) & (t > cut) & (e > 0.0) & np.isfinite(y + e + d)
    filt = lambda z: z - gaussian_filter1d(z, 28.0)
    f = y / t.clip(0.2)
    f = np.where(valid, f, 1.0)
    f = filt(f)
    wt = valid / np.hypot(e / t.clip(0.2), 0.022)
    # Project residual transmission and its derivative from the spectrum.
    columns = [np.ones(len(x)), filt(t), filt(d), filt(np.gradient(d))]
    if leak is not None:
        q = leak
        source = np.where(q[3] > 0.0, q[1] / q[4].clip(0.25), 1.0)
        columns.extend([filt(source), filt(np.gradient(source))])
    p = np.linalg.qr(np.column_stack(columns) * wt[:, None])[0]
    r = f * wt
    r -= p @ (p.T @ r)
    return x, r * wt, wt, p


def score(x, a, w, q, T, b, s):
    v, z = template(T, b, s)
    data = np.interp(x[:, None] - V, v, z)
    num = a @ data
    data *= w[:, None]
    denom = np.sum(data ** 2, axis=0) - np.sum((q.T @ data) ** 2, axis=0)
    return np.stack([num, np.maximum(denom, 1.0e-8)])


def summary(comb):
    num, den = comb
    cc = num / np.sqrt(den)
    j = np.argmax(cc)
    peak = V[j]
    if 0 < j < len(V) - 1:
        a, b, c = cc[j - 1 : j + 2]
        peak += 0.25 * (c - a) / max(1.0e-10, 2 * b - a - c)
    far = abs(V - peak) > 45.0
    rms = max(1.0e-5, float(np.std(cc[far])))
    return dict(
        rv=peak,
        score=cc[j],
        other_peak=cc[far].max(),
        background=rms,
        strength=cc[j] / rms,
        contrast=(cc[j] - cc[far].max()) / rms,
        amplitude=num[j] / den[j],
        edge=bool(j in (0, len(V) - 1)),
    )


def ccf(quick=False):
    records = read("results/scr_locks.csv")
    z = np.load("scratch/scr_locks.npz")["spec"]
    mask = {
        (a["date"], a["chip"], a["nod"]): d
        for a, d in zip(records, z)
        if a["component"] == "A" and a["lock"] == "True"
    }
    groups = defaultdict(list)
    for a, d in zip(records, z):
        if a["lock"] != "True":
            continue
        key = (a["date"], a["chip"], a["nod"])
        if key not in mask:
            continue
        if quick and (a["nod"] != "all" or a["component"] == "B minus mirror"):
            continue
        groups[a["date"], a["component"], a["nod"]].append((a, d, mask[key]))
    measurements = []
    comb = []
    curves = []
    for (day, host, nod), batches in groups.items():
        b = band(batches[0][0])
        if quick:
            mods = [950, 2200] if b != "K" else [2200]
        elif host == "A":
            mods = [2200] if nod != "all" or b == "K" else [2200, 950]
        elif nod == "all":
            mods = [900, 950, 1000, 1300, 2200]
        else:
            mods = [950]
        active = [("standard", 0.80, False)]
        if not quick and nod == "all" and host == "B":
            active.extend([("leak", 0.8, True), ("high transmission", 0.94, False)])
        for tag, cut, clean in active:
            norm = [(a, detrend(d, a, cut, leak if clean else None)) for a, d, leak in batches]
            for T in mods:
                if tag != "standard" and T != 950:
                    continue
                widths = [5.0, 10.0] if quick else [2.5, 4.0, 6.0, 8.0, 10.0, 14.0, 18.0, 25.0]
                track = []
                for sig in widths:
                    spectra = []
                    h = dict(date=day, component=host, nod=nod, band=b, variant=tag, t=T, sig=sig)
                    for a, args in norm:
                        uv = score(*args, T, b, sig)
                        spectra.append(uv)
                        measurements.append(dict(**h, chip=a["chip"], **summary(uv)))
                    total = np.sum(spectra, axis=0)
                    result = summary(total)
                    info = dict(**h, chips="|".join(a["chip"] for a, _, _ in batches), **result)
                    comb.append(info)
                    track.append(info)
                    if (
                        not quick
                        and nod == "all"
                        and T in (950, 2200)
                        and sig in (4.0, 8.0, 14.0)
                        and tag == "standard"
                    ):
                        for vel, val in zip(V, total[0] / np.sqrt(total[1])):
                            curves.append(dict(**h, v=vel, score=val))
                peak = max(track, key=lambda r: r["score"])
                if nod == "all" and tag == "standard":
                    print(
                        day,
                        host,
                        T,
                        peak["chips"],
                        peak["sig"],
                        *[
                            round(peak[k], 2)
                            for k in ("rv", "score", "strength", "contrast", "amplitude")
                        ],
                        flush=True
                    )
        folder = "scratch/" if quick else "results/"
        save(folder + "scr_vel_chips.csv", measurements)
        save(folder + "scr_vel.csv", comb)
    if not quick:
        save("results/scr_ccf.csv", curves)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--reuse", action="store_true")
    args = ap.parse_args()
    if args.prepare:
        prepare()
    else:
        if not args.reuse:
            calibrate()
        ccf(args.quick)
