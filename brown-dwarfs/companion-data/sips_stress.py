"""Functional velocity transfer, cross-contamination and extrapolation checks.

Shifts applied here are artificial operations on the actual extracted lines.
Both epochs and their original noise enter, so this is a response diagnostic.
"""
import sys
from collections import defaultdict

import numpy as np
from astropy.time import Time

from inventory import read, save
from lcr_rv import coadd, peak
from orbits import JD, projected
from sips_rv import calibrate, gaia_peak


def coadds(block):
    grid = np.arange(
        np.floor(min(a[0, 0] for _, a in block)), np.ceil(max(a[0, -1] for _, a in block)), 1.0
    )
    q = defaultdict(list)
    for r, (x, y, s, ok, T, dv) in block:
        trans = T.clip(0.3)
        v = y / trans
        err = np.hypot(s / trans, 0.02 + 0.15 * (1.0 - T))
        good = (ok > 0) & (T > 0.80) & (abs(dv) < 0.08) & (abs(v - 1) < np.maximum(0.65, 5.0 * err))
        if good.sum() < 250:
            continue
        wt = good / err ** 2
        interp = lambda u: np.interp(grid, x, u, left=0.0, right=0.0)
        q[r["key"], r["profile"]].append((interp(v * wt), interp(wt)))
    return {k: coadd(z, 4.5, 60.0) for k, z in q.items()}


def mix(first, other, shift, leak):
    v, w = first
    g, u = other
    pix = np.arange(len(v))
    a = np.interp(pix - shift, pix, v)
    c = np.interp(pix - shift, pix, w, left=0.0, right=0.0)
    if not leak:
        return a, c
    return a * (1.0 - leak) + g * leak, np.minimum(c, u)


def check(dest):
    meta, data = calibrate(dest)
    groups = defaultdict(list)
    for r, a in data:
        if r["mode"] == "main":
            groups[r["order"], r["chip"]].append((r, a))
    obs = {k: coadds(g) for k, g in groups.items()}
    cases = [r for r in read(dest + "sips_test.csv") if r["noise_floor"] == "0.5"]
    out = []
    phases = []
    for r in cases:
        t, u, k = r["start"], r["end"], r["which"]
        t0 = Time([float(r["bjd1"]), float(r["bjd2"])], format="jd", scale="tdb").tcb.jd - JD
        s = gaia_peak(r["source_id"])
        c = np.array([float(s[a]) for a in "AFBG"])
        p, e, ph, plx, T = [
            float(s[a]) for a in ("grid_day", "ecc", "phase", "parallax_mas", "span_d")
        ]
        eta = np.arange(2048) / 2048.0
        ref = dict(
            source_id=r["source_id"], component=k, start=t, end=u, period=p, observed=r["median"]
        )
        for step in np.linspace(-0.5, 0.5, 101):
            pp = 1.0 / (1.0 / p + step / T)
            v, _ = projected(c, t0[None, :], pp, e, eta[:, None], plx)
            y = abs(v[:, 1] - v[:, 0])
            pred, _ = projected(c, t0, pp, e, ph, plx)
            phases.append(
                dict(
                    **ref,
                    d_resolution=step,
                    trial_day=pp,
                    same_phase_dv=abs(np.diff(pred)[0]),
                    fraction_lt_half=np.mean(y < 0.5),
                    fraction_lt_1=np.mean(y < 1.0),
                    minimum=np.min(y),
                    median=np.median(y)
                )
            )
        second = "primary" if k == "secondary" else "secondary"
        shift = float(r["predicted_abs_change"])
        for leak in (0.0, 0.05, 0.15, 0.35, 0.5):
            for dv in (-shift, 0.0, shift):
                matches = []
                for pair, d in obs.items():
                    keys = [(t, k), (u, k), (t, second), (u, second)]
                    if any(d.get(w) is None for w in keys):
                        continue
                    a, b, x, y = [d[w] for w in keys]
                    val = peak(mix(a, x, 0.0, leak), mix(b, y, dv, leak), reach=13)
                    if val and val["r"] > 0.4:
                        matches.append(val["v"])
                if matches:
                    out.append(
                        dict(
                            **ref,
                            leak=leak,
                            added=dv,
                            n=len(matches),
                            recovered=np.median(matches),
                            scatter=np.std(matches),
                            median_shift=np.median(matches) - float(r["median"])
                        )
                    )
    save(dest + "sips_injection.csv", out)
    save(dest + "sips_phase.csv", phases)
    for x in out:
        if x["leak"] in (0.0, 0.15, 0.5) and x["added"] > 0:
            print(x["component"], x["leak"], x["n"], x["added"], x["recovered"])


if __name__ == "__main__":
    check("scratch/" if "--partial" in sys.argv else "results/")
