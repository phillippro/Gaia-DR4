"""Published-ephemeris pixel contrasts and sector-preserving phase controls."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy.stats import median_abs_deviation as mad

from pixels import DIR, Stamp

OUT = DIR / "results"
OUT.mkdir(exist_ok=True)


def event(a, center):
    """Finite-exposure normalized linear contrast. Trend is fitted on two sidebands."""
    left, right = np.searchsorted(a.t, [center - 1.8 * a.h, center + 1.8 * a.h])
    ids = np.arange(left, right)
    u = (a.t[ids] - center) / a.h
    ons = abs(u) <= 0.5
    before = u < -0.65
    after = u > 0.65
    counts = [int(mask.sum()) for mask in (ons, before, after)]
    if min(counts) < 3:
        return None, counts
    # The science contrast is fixed by times and quality flags, independent of injected flux.
    # If an exposure touches the edge, integrate the top-hat over the exposure footprint.
    e = a.texp / a.h
    q = np.clip(
        (np.minimum(0.5, u + e * 0.5) - np.maximum(-0.5, u - e * 0.5)) / e, 0, 1
    )
    j = (q > 0) | before | after
    u = u[j]
    ids = ids[j]
    q = q[j]
    # Sidebands determine the continuum weights. The matched on-pulse weights
    # have unit response to the integrated top-hat, even at coarse cadence.
    sig = q > 0
    w = q / np.dot(q, q)
    x = np.column_stack((np.ones_like(u), u))
    xx = x[~sig]
    w[~sig] = -xx @ np.linalg.solve(xx.T @ xx, x.T @ w)
    # Mean-one limb-darkened injection with a linear limb coefficient of 0.55
    # and crossing the central chord. Exposure integrated on 15 substeps.
    phase = u[:, None] + ((np.arange(15) + 0.5) / 15 - 0.5) * e
    profile = np.mean(
        (0.45 + 0.55 * np.sqrt(np.maximum(1 - 4 * phase**2, 0)))
        * (np.abs(phase) <= 0.5),
        axis=1,
    ) / (0.45 + 0.55 * np.pi / 4)
    return (ids, w, profile), counts


def blocked(a, c):
    return a.key == "A" and abs(c - 2561.2739) < 0.25


def shifted(a, centers):
    # Require a common phase shift for every event in each sector. The shift
    # range is limited by both the start and end of that sector's coverage.
    low = max(a.t[0] - min(centers), -a.p / 2)
    high = min(a.t[-1] - max(centers), a.p / 2)
    n = int(np.ceil((high - low) / max(a.texp, 0.009)))
    for delta in np.linspace(low, high, n, endpoint=False):
        if abs(delta) < 2.6 * a.h:
            continue
        cs = np.asarray(centers) + delta
        if any(blocked(a, c) for c in cs):
            continue
        windows = [event(a, c)[0] for c in cs]
        if all(w is not None for w in windows):
            yield delta, windows


def noise(a, centers):
    """Independent positions throughout the sector form a robust pixel noise metric."""
    rows = []
    for ct in np.arange(a.t[0], a.t[-1], a.h * 0.5):
        dt = (ct - a.t0 + a.p / 2) % a.p - a.p / 2
        if abs(dt) < 2.6 * a.h or blocked(a, ct):
            continue
        e, _ = event(a, ct)
        if e is None:
            continue
        ix, w, _ = e
        rows.append(w @ a.f[ix])
    y = np.array(rows)
    # Project out a constant and an affine gradient in every difference image.
    base = np.column_stack([np.ones(49), a.x - 3, a.y - 3])
    Q = null_space(base.T)
    resid = y @ Q
    resid -= np.median(resid, axis=0)
    scale = mad(resid, axis=0, scale="normal")
    ratio = np.abs(resid / scale)
    keep = np.percentile(ratio, 85, axis=1) < 4
    sub = resid[keep]
    # Shrink the full robust covariance to an isotropic target in sky-free space.
    cov = np.cov(sub, rowvar=False)
    damp = 0.35
    C = (1 - damp) * cov + damp * np.eye(len(cov)) * np.median(np.diag(cov))
    W = Q @ np.linalg.inv(C) @ Q.T
    return W, len(y), int(keep.sum()), y


def train(a, windows):
    iv = np.array([1 / np.dot(w, w) for _, w, _ in windows])
    weights = iv / iv.sum()
    ids = np.concatenate([ix for ix, w, p in windows])
    w = np.concatenate([k * g[1] for k, g in zip(weights, windows)])
    profile = np.concatenate([g[2] for g in windows])
    return ids, w, profile


def prepare(a):
    candidates = []
    good = []
    ev = []
    centers = a.t0 + np.unique(np.rint((a.t - a.t0) / a.p).astype(int)) * a.p
    for c in centers:
        near = np.min(abs(a.t - c)) * 24
        alive = (c >= a.t.min() - 0.5 * a.h) & (c <= a.t.max() + 0.5 * a.h)
        e, count = event(a, c)
        reason = "use"
        if blocked(a, c):
            reason = "asteroid_veto"
        elif not alive:
            reason = "outside"
        elif not count[0]:
            reason = "gap"
        elif e is None:
            reason = "incomplete"
        rec = {
            "target": a.key,
            "sector": a.s,
            "btjd": c,
            "cycle": round((c - a.t0) / a.p),
            "nearest_h": near,
            "in_event": count[0],
            "left": count[1],
            "right": count[2],
            "decision": reason,
        }
        if e is not None:
            ix, w, _ = e
            d = w @ a.f[ix]
            rec.update(
                ap_ppm=1e6 * (w @ a.flux[ix]),
                sky_change=w @ a.sky[ix],
                dx=w @ a.cx[ix],
                dy=w @ a.cy[ix],
                peak_pixel=int(np.argmax(d)),
            )
        if reason == "use":
            good.append(c)
            ev.append(e)
        candidates.append(rec)
    s = {
        "target": a.key,
        "sector": a.s,
        "n_samples": len(a.t),
        "first_btjd": a.t[0],
        "last_btjd": a.t[-1],
        "nearest_h": min(r["nearest_h"] for r in candidates),
        "events_with_data": sum(r["in_event"] > 0 for r in candidates),
        "n_use": len(good),
    }
    if not good:
        return candidates, s, None
    W, nt, nclean, noise_images = noise(a, good)
    temp = a.templates([[0, 0]])[0]
    # Normalize the sector noise metric for the number of usable events.
    iv = np.array([1 / np.dot(e[1], e[1]) for e in ev])
    W *= iv.sum() / np.median(iv)
    for e, r in zip(ev, [r for r in candidates if r["decision"] == "use"]):
        ix, w, _ = e
        d = w @ a.f[ix]
        rec = (temp @ W @ d) / (temp @ W @ temp)
        r["pixel_ppm"] = rec
        r["image_rms"] = np.std(d)
    ids, w, _pr = train(a, ev)
    raw = w @ a.f[ids]
    # No light-curve clipping. The same geometric masks are used for the controls.
    offsets = []
    off = []
    response = []
    packed = []
    for dd, windows in shifted(a, good):
        ii, g, p = train(a, windows)
        offsets.append(dd)
        off.append(g @ a.f[ii])
        response.append(g @ p)
        packed.append((ii, g, p))
    if len(off) < 12:
        raise ValueError(f"insufficient control shifts for {a.key} S{a.s}")
    off = np.stack(off)
    s.update(
        n_train=nt,
        n_clean=nclean,
        n_offsets=len(off),
        raw_ppm=temp @ W @ raw / (temp @ W @ temp),
        raw_z=temp @ W @ raw / np.sqrt(temp @ W @ temp),
        null_ppm=mad(off @ W @ temp, scale="normal") / (temp @ W @ temp),
        mean_injection_response=np.mean(response),
    )
    # Use a direct additive replay on the original time × pixel cube. Each
    # admissible control is replayed once per simulated source, preserving
    # ordering and all cadence-level covariances.
    return (
        candidates,
        s,
        {
            "a": a,
            "raw": raw,
            "off": off,
            "W": W,
            "offsets": offsets,
            "response": np.asarray(response),
            "packed": packed,
            "noise": noise_images,
            "events": [e[1] @ a.f[e[0]] for e in ev],
            "centers": good,
        },
    )


def all_stamps():
    cov = pd.read_csv(DIR / "mast_coverage.csv")
    rows = []
    events = []
    fields = {}
    for key, g in cov.groupby("target"):
        fields[key] = []
        for sec in g.sector:
            a = Stamp(key, int(sec))
            a.fit_prf()
            rec, s, z = prepare(a)
            events.extend(rec)
            rows.append(s)
            print(
                key,
                sec,
                s["n_use"],
                s.get("n_offsets"),
                round(s.get("raw_ppm", np.nan)),
                flush=True,
            ) if z else print(key, sec, "no eligible event", flush=True)
            if z:
                fields[key].append(z)
    pd.DataFrame(rows).to_csv(
        OUT / "sector_status.csv", index=False, float_format="%.11g"
    )
    pd.DataFrame(events).to_csv(
        OUT / "event_status.csv", index=False, float_format="%.11g"
    )
    return fields


if __name__ == "__main__":
    all_stamps()
