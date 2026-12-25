"""Differential Luhman 16 velocities at 2.3 microns.

Two checks: match B against A on each night, or match each component to
itself on other dates, then solve for the change in A minus B. Edges on
the night graph reuse photons, so only differences of nightly estimates
are used downstream. Repeated reductions are sensitivity diagnostics.
"""
from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d

from atmosphere import C
from inventory import read, save
from lcr_lock import stack
from legacy import normalize


def ingest(partial=False, alt=False):
    rr = read(("scratch" if partial else "results") + "/lcr_lock.csv")
    x = np.load("scratch/lcr_lock.npz")["spec"]
    assert len(rr) == len(x)
    if alt:
        meta, y = stack("scratch" if partial else "input")
        bykey = {(r["frame"], r["chip"]): s for r, s in zip(meta, y)}
    obs = {}
    for r, item in zip(rr, x):
        if r["lock"] != "True" or r["profile_ok"] != "True":
            continue
        if alt:
            s = bykey[(r["frame"], r["chip"])]
            c = 5 + "AB".index(r["host"])
            new = normalize(s[c], s[c + 2])
            if new is None:
                continue
            item[1:4] = new
        obs[(r["frame"], r["chip"], r["host"])] = (r, item)
    both = []
    for (file, chip, c), (r, item) in obs.items():
        if c != "A" or (file, chip, "B") not in obs:
            continue
        t, item2 = obs[file, chip, "B"]
        if abs(float(t["zero"]) - float(r["zero"])) > 2.8:
            continue
        both += [(r, item), (t, item2)]
    return both


def resample(obs, cut=0.68, nod=None):
    grids = {}
    groups = defaultdict(list)
    for r, (wave, flux, error, ok, T, dv) in obs:
        if nod and r["nod"] != nod:
            continue
        i = int(r["chip"])
        x = C * np.log(wave) + C * np.log1p(float(r["bary_kms"]) / C)
        if i not in grids:
            grids[i] = np.arange(np.ceil(x[0]) - 52, np.floor(x[-1]) + 52, 1.0)
        grid = grids[i]
        t = T.clip(0.2)
        y = flux / t
        err = np.hypot(error / t, 0.018 + 0.105 * (1.0 - T))
        valid = (
            ok.astype(bool)
            & (T > cut)
            & (abs(dv) < 0.095)
            & np.isfinite(y)
            & (abs(y - 1) < np.maximum(0.48, 4.0 * err))
        )
        w = valid / err ** 2
        sample = lambda a: np.interp(grid, x, a, left=0.0, right=0.0)
        groups[int(r["night"]), i, r["host"]].append((sample(w * y), sample(w)))
    return groups


def coadd(group, blur=5.5, high=80.0):
    y, w = np.sum(group, axis=0)

    def divide(s):
        W = gaussian_filter1d(w, s)
        return gaussian_filter1d(y, s) / W.clip(0.001), W

    f, wt = divide(blur)
    c, _ = divide(high)
    typical = np.percentile(wt, 80)
    if typical <= 0.0:
        return
    ratio = wt / typical
    return f / c.clip(0.35) - 1.0, np.where((ratio > 0.25) & (c > 0.5), np.minimum(ratio, 1.6), 0.0)


def peak(first, second, reach=11):
    # Compare two band-limited, continuum-normalized spectra. The
    # common velocity grid has 1 km/s spacing. A fixed pixel set is
    # used across offsets, so gaps cannot drive the peak.
    a, wa = first
    b, wb = second
    good = minimum_filter1d(((wa * wb) > 0).astype(int), 2 * reach + 1) > 0
    k = np.flatnonzero(good)[reach:-reach]
    if len(k) < 250:
        return
    w = wa[k] * wb[k]
    w = np.sqrt(w) / np.sum(np.sqrt(w))

    def norm(d):
        y = d - (d * w).sum(-1, keepdims=True)
        return y / np.sqrt((y * y * w).sum(-1, keepdims=True))

    x = np.arange(-reach, reach + 1)
    # shift >0 puts spectrum 2 redward of spectrum 1.
    ix = k[None, :] + x[:, None]
    cc = 0.5 * np.sum(w * (norm(a[k]) * norm(b[ix]) + norm(b[k]) * norm(a[ix[::-1]])), axis=1)
    i = cc.argmax()
    if i == 0 or i == len(x) - 1:
        return
    p, q, r = cc[i - 1 : i + 2]
    v = x[i] + 0.5 * (p - r) / (p + r - 2.0 * q)
    curvature = 2.0 * q - p - r
    return dict(v=v, r=q, pixels=len(k), curvature=curvature)


def nightly(groups, width=5.5, boost=0.0, high=80.0):
    keys = sorted(groups)
    nights = sorted(set(d[0] for d in keys))
    stacks = {}
    for key, g in groups.items():
        s = coadd(g, np.hypot(width, boost if key[2] == "A" else 0.0), high)
        if s is not None:
            stacks[key] = s
    direct = []
    edges = []
    for c in range(1, 5):
        for night in nights:
            a, b = (stacks.get((night, c, h)) for h in "AB")
            if a is None or b is None:
                continue
            q = peak(b, a)
            if q is not None:
                direct.append(dict(night=night, chip=c, n=len(groups[night, c, "A"]), **q))
        for start, end in combinations(nights, 2):
            knots = [(start, c, "A"), (end, c, "A"), (start, c, "B"), (end, c, "B")]
            if not all(k in stacks for k in knots):
                continue
            a, b, d, e = [stacks[k] for k in knots]
            first = peak(a, b)
            second = peak(d, e)
            if not first or not second:
                continue
            edges.append(
                dict(
                    start=start,
                    end=end,
                    chip=c,
                    dA=first["v"],
                    dB=second["v"],
                    rA=first["r"],
                    rB=second["r"],
                    change=first["v"] - second["v"],
                    n1=first["pixels"],
                    n2=second["pixels"],
                )
            )
    return nights, direct, edges


def graph(nights, edges, include):
    # Equal weight per edge/chip passing the correlation criterion.
    # Robust fit, with an arbitrary additive constant removed.
    y = []
    m = []
    for r in edges:
        if r["chip"] not in include or min(r["rA"], r["rB"]) < 0.40:
            continue
        w = np.zeros(len(nights))
        w[nights.index(r["start"])] = -1.0
        w[nights.index(r["end"])] = 1.0
        m.append(w)
        y.append(r["change"])
    if not y:
        return np.full(len(nights), np.nan)
    B = np.stack(m)
    v = np.array(y)
    if np.linalg.matrix_rank(B) < len(nights) - 1:
        return np.full(len(nights), np.nan)
    u = np.ones(len(y))
    for _ in range(12):
        sol = np.linalg.lstsq(B * u[:, None], u * v, rcond=None)[0]
        u = (1.0 + ((B @ sol - v) / 1.0) ** 2) ** (-0.25)
    return sol


def summarize(nights, direct, edges):
    tab = []
    allchips = [1, 2, 3, 4]
    graph_mean = graph(nights, edges, allchips)
    graph_jack = np.stack([graph(nights, edges, [j for j in allchips if j != c]) for c in allchips])
    for i, night in enumerate(nights):
        d = [r for r in direct if r["night"] == night and r["r"] > 0.4]
        vv = np.array([r["v"] for r in d])
        point = np.median(vv) if len(vv) else np.nan
        jack = graph_jack[:, i]
        tab.append(
            dict(
                night=night,
                chips=len(vv),
                direct=point,
                scatter=np.std(vv) if len(vv) else np.nan,
                relative=graph_mean[i],
                jack_se=np.sqrt(3.0) * np.std(jack),
                **{f"omit{j+1}": x for j, x in enumerate(jack)},
            )
        )
    return tab


def main(partial=False, brief=False):
    variants = []
    dest = "scratch/" if partial else "results/"
    for alt in (False, True):
        obs = ingest(partial, alt)
        if not alt:
            frames = defaultdict(dict)
            for r, _ in obs:
                frames[int(r["night"])][r["frame"]] = r
        for tag, nod, cut, width, boost, high in [
            ("main", None, 0.68, 5.5, 0.0, 80.0),
            ("smooth", None, 0.68, 9.0, 0.0, 80.0),
            ("narrow", None, 0.68, 3.0, 0.0, 80.0),
            ("mask", None, 0.88, 5.5, 0.0, 80.0),
            ("broaden A", None, 0.68, 5.5, 9.0, 80.0),
            ("nod A", "A", 0.68, 5.5, 0.0, 80.0),
            ("nod B", "B", 0.68, 5.5, 0.0, 80.0),
            ("filter", None, 0.68, 5.5, 0.0, 42.0),
        ]:
            groups = resample(obs, cut, nod)
            nights, direct, edges = nightly(groups, width, boost, high)
            rows = summarize(nights, direct, edges)
            if alt:
                tag = "Gaussian"
            for r in rows:
                meta = list(frames[r["night"]].values())
                variants.append(
                    dict(
                        method=tag,
                        **r,
                        exposures=len(meta),
                        mjd=np.mean([float(g["mjd"]) for g in meta]),
                        bjd_tdb=np.mean([float(g["bjd_tdb"]) for g in meta]),
                    )
                )
            if tag == "main":
                save(dest + "lcr_direct.csv", direct)
                save(dest + "lcr_edges.csv", edges)
            print(
                tag,
                " ".join(
                    [str(round(r["direct"], 2)) + "/" + str(round(r["relative"], 2)) for r in rows]
                ),
                flush=True,
            )
            if alt or brief:
                break
        if brief:
            break
    save(dest + "lcr_variants.csv", variants)


if __name__ == "__main__":
    import sys

    main("--partial" in sys.argv, "--brief" in sys.argv)
