"""Blind velocity checks on the CRIRES J-band extractions.

These are stress tests, not adopted velocities. Scores and competing peaks
measure shape consistency. Correlated pixels and model mismatch matter.
"""
from functools import lru_cache

import numpy as np
from scipy.signal import fftconvolve

from atmosphere import C, gfilter
from inventory import read, save
from legacy import average, grouped


@lru_cache(maxsize=12)
def template(t, rot, band="nir", width=2.6):
    with np.load("input/bt.npz") as a:
        x = a[band]
        f = a[band + str(t)].astype(float)
    dx = x[1] - x[0]
    if rot:
        v = np.arange(-int(rot / dx), int(rot / dx) + 1) * dx
        q = np.maximum(1.0 - (v / rot) ** 2, 0.0)
        ker = 0.8 * np.sqrt(q) + 0.3 * np.pi * q
        f = fftconvolve(f, ker / ker.sum(), mode="same")
    smooth = gfilter(f, width / dx)
    high = gfilter(smooth, (85.0 if band == "nir" else 580.0) / dx)
    return x, smooth / high - 1.0


def projection(y, W, mat, X):
    # Subtract a weighted nuisance subspace on both data and templates.
    scale = np.sqrt(W)
    q, r = np.linalg.qr(scale[:, None] * X)
    z = scale * y
    z -= q @ (q.T @ z)
    B = scale[:, None] * mat
    B -= q @ (q.T @ B)
    norm = np.maximum(1.0e-9, np.linalg.norm(B, axis=0))
    dot = z @ B
    return dot / norm, dot / (norm * norm), np.linalg.norm(z)


def peak(v, score, gap=36.0):
    i = np.argmax(score)
    pos = v[i]
    if 0 < i < len(v) - 1:
        a, b, c = score[i - 1 : i + 2]
        pos += 0.5 * (a - c) / min(a - 2 * b + c, -1.0e-10) * (v[i + 1] - v[i])
    other = abs(v - pos) > gap
    avg = score[other].mean()
    sigma = np.std(score[other])
    return dict(
        best_kms=pos,
        score=score[i],
        sn=(score[i] - avg) / max(0.001, sigma),
        alternate=score[other].max(),
        other_kms=v[other][np.argmax(score[other])],
        margin=score[i] - score[other].max(),
    )


def ccf(data, fields, t, rot, xcut=0.82, sm=45.0, v=np.arange(-160.0, 160.1, 1.0)):
    w, f, e, ok, T, dv = data
    m = ok.astype(bool) & (T > xcut) & (abs(dv) < 0.038) & (e < 0.33)
    if m.sum() < 180:
        return
    x = C * np.log(w) + C * np.log1p(fields["bary_kms"] / C)
    # Transmission corrected flux, robust weights for residuals near tellurics.
    f = f / np.maximum(T, 0.25)
    sig = np.hypot(e / np.maximum(T, 0.25), 0.033 + 0.25 * (1.0 - T))
    m &= abs(f - 1.0) < np.maximum(5.0 * sig, 0.42)
    t0 = sm / np.median(np.diff(x))
    cont = gfilter(np.where(m, f, 0.0), t0) / np.maximum(0.01, gfilter(m * 1.0, t0))
    keep = m & (cont > 0.55)
    if keep.sum() < 150:
        return
    a, g = template(t, rot)
    mat = np.interp(x[keep, None] - v[None, :], a, g)
    # Project out residual telluric depth and position, low-frequency structure.
    u = np.linspace(-1, 1, len(x))
    X = np.stack([np.ones_like(u), u, u * u, T - 1.0, dv], axis=1)[keep]
    y = (f - cont)[keep]
    W = 1.0 / (sig[keep] ** 2 + (y * 0.23) ** 2)
    score, scale, norm = projection(y, W, mat, X)
    r = peak(v, score)
    i = score.argmax()
    r.update(scale=scale[i], n_used=keep.sum(), corr=score[i] / norm)
    return r, score


def samples(which):
    info = read("results/" + which + "_old_calibration.csv")
    data = np.load("scratch/" + which + "_old_stack.npz")
    for alt in [False, True] if which == "indi" else [False]:
        for fields, w, items, meta in grouped(which, alt=alt):
            row = next(
                (
                    r
                    for r in info
                    if r["key"] == fields["key"]
                    and r["component"] == fields["component"]
                    and int(r["chip"]) == fields["chip"]
                ),
                None,
            )
            if not row or row["lock"] != "True":
                continue
            key = fields["key"] + "_" + fields["component"] + "_" + str(fields["chip"])
            wave, _, _, _, T, dv = data[key]
            for subset in ["all"] if alt else ["all", "A", "B"]:
                take = [x for x, r in zip(items, meta) if subset == "all" or r["nod"] == subset]
                if len(take) < 2:
                    continue
                fw, err, ok = average(take)
                yield dict(
                    **fields,
                    extraction="gaussian" if alt else "main",
                    subset=subset,
                    n_sub=len(take)
                ), (wave, fw, err, ok, T, dv)
    data.close()


def main():
    from collections import defaultdict

    rows = []
    allrows = []
    for which in ["indi", "gj"]:
        t = 1300 if which == "indi" else 2200
        group = defaultdict(list)
        for k, data in samples(which):
            for rot, cut in [(20, 0.82), (10, 0.82), (35, 0.82), (20, 0.94)]:
                if (k["subset"] != "all" or k["extraction"] != "main") and (
                    rot != 20 or cut != 0.82
                ):
                    continue
                q = ccf(data, k, t, rot, xcut=cut)
                if not q:
                    continue
                r, s = q
                rows.append(dict(**k, model_K=t, vsini=rot, transmit=cut, **r))
                fields = (
                    k["component"],
                    str(k["setting"]) if which == "indi" else k["key"],
                    k["extraction"],
                    k["subset"],
                    rot,
                    cut,
                )
                group[fields].append((k["chip"], s))
        for (comp, night, method, subset, rot, cut), v in group.items():
            chips, curves = zip(*v)
            x = np.arange(-160.0, 160.1, 1.0)
            score = np.sum(curves, axis=0) / np.sqrt(len(v))
            summary = peak(x, score)
            allrows.append(
                dict(
                    component=comp,
                    key=night,
                    extraction=method,
                    subset=subset,
                    vsini=rot,
                    transmit=cut,
                    chips="|".join(map(str, chips)),
                    **summary
                )
            )
            if method == "main" and subset == "all" and cut == 0.82 and rot == 20:
                print(comp, night, {k: round(a, 2) for k, a in summary.items()}, flush=True)
    save("results/jband_chips.csv", rows)
    save("results/jband_peaks.csv", allrows)


if __name__ == "__main__":
    main()
