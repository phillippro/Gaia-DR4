"""Independent telluric scales on A and B, before differencing their velocities."""
import json
from pathlib import Path

import numpy as np

from atmosphere import Sky
from inventory import read, save
from legacy import normalize, template_lock


def stack(root):
    m = read(root + "/lcr.csv")
    z = np.load(root + "/lcr_spectra.npz")["spec"].astype(float)
    assert len(z) == len(m)
    return m, z


def good(r):
    return (
        float(r["loss"]) < 0.085
        and abs(float(r["sep_px"]) - float(r["expected_px"])) < 1.65
        and float(r["snr_b"]) > 4.0
        and 0.30 < float(r["flux_ratio"]) < 1.25
        and float(r["trace_scatter"]) < 0.90
    )


def calibrate(r, s, sky):
    w = np.linspace(float(r["start_nm"]), float(r["end_nm"]), len(s[0]))
    hdr = {
        k: r[k]
        for k in [
            "frame",
            "dp_id",
            "pair_id",
            "night",
            "date",
            "nod",
            "chip",
            "mjd",
            "bjd_tdb",
            "setting",
            "airmass",
            "bary_kms",
        ]
    }
    rows = []
    data = []
    for i, h in enumerate("AB"):
        obs = normalize(s[i], s[i + 2])
        if obs is None:
            continue
        f, e, ok = obs
        q = template_lock(w, f, e, ok, sky, float(r["airmass"]), 1.55)
        if q is None:
            continue
        stats, wave, T, dv = q
        lock = (
            stats["gap"] > 2.5
            and stats["coarse_snr"] > 4.0
            and stats["se"] < 0.7
            and stats["rms"] < 0.22
        )
        rec = dict(
            **hdr,
            host=h,
            profile_ok=bool(good(r)),
            snr=np.median(1.0 / e[ok]),
            **stats,
            lock=bool(lock)
        )
        rows.append(rec)
        data.append(np.stack([wave, f, e, ok, T, dv]))
    return rows, np.array(data)


def main(partial=False):
    root = "scratch" if partial else "input"
    info, z = stack(root)
    sky = Sky("k")
    dest = Path("scratch/lock_lcr")
    dest.mkdir(exist_ok=True)
    out = []
    allblocks = []
    for i in range(0, len(info), 4):
        p = dest / (info[i]["frame"] + ".npz")
        if not p.exists():
            a = []
            b = []
            for j in range(i, i + 4):
                rows, vals = calibrate(info[j], z[j], sky)
                a.extend(rows)
                b.extend(vals)
            np.savez(p, meta=json.dumps(a, default=float), spec=np.array(b))
        with np.load(p) as f:
            rows = json.loads(str(f["meta"]))
            d = f["spec"]
        out += rows
        allblocks.extend(d)
        print(
            info[i]["frame"],
            sum(r["lock"] for r in rows),
            sum(r["profile_ok"] for r in rows),
            " ".join([str(round(r["zero"], 2)) if r["lock"] else "_" for r in rows]),
            flush=True,
        )
    save(("scratch" if partial else "results") + "/lcr_lock.csv", out)
    np.savez("scratch/lcr_lock.npz", spec=allblocks)


if __name__ == "__main__":
    import sys

    main("--partial" in sys.argv)
