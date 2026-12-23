"""Audit two Gaia peaks. Input is the survey directory with phot/ and results/.
The rank is exact only for one fixed event index and exchangeable visit scores.
It is a lower bound on the tail after testing other time windows."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

PEAKS = {1893450424231141504: 1212.86, 4343557708431977344: 119.37}


def scores(f, e, use):
    w = np.where(use, e**-2, 0.0)
    W = w.sum(axis=1)
    flux = (w * np.where(use, f, 0.0)).sum(axis=1) / W
    center = np.median(flux)
    mad = 1.4826022185 * np.median(abs(flux - center))
    sd = np.sqrt(1 / W + max(0.0, mad**2 - np.median(W**-0.5) ** 2))
    z = (flux - np.average(flux, weights=sd**-2)) / sd
    return flux, sd, z, w / W[:, None]


def audit(root, sid, t0, vet):
    with np.load(root / "phot" / f"{sid}.npz") as d:
        t, f, e, tid, flags, good = [
            d[k] for k in ["t", "flux", "err", "tid", "flags", "good"]
        ]
    _, _, z0, w0 = scores(f, e, good)
    times = (t * w0).sum(1)
    k = np.argmin(abs(times - t0))
    assert abs(times[k] - t0) < 0.01
    row = vet[(vet.source_id == sid) & (vet.origin == "OO")].iloc[0]
    assert row.g_tid == "id" + str(tid[k]) and np.isclose(row.g_z, z0[k], atol=1e-6)
    out = []
    for mode, mask in [
        ("nominal", good),
        ("exclude_bit7", good & ((flags & 128) == 0)),
    ]:
        # Apply the same cuts to all comparison visits.
        keep = mask.sum(1) >= 5
        if not keep[k]:
            continue
        s = np.flatnonzero(keep)
        i = np.flatnonzero(s == k)[0]
        flux, sd, z, w = scores(f[s], e[s], mask[s])
        tm = (t[s] * w).sum(1)
        m = np.median(flux)
        j = np.flatnonzero(mask[k])
        dev = f[k, j] - flux[i]
        scatter = np.sum((dev / e[k, j]) ** 2)
        # Examine the mean after removing each CCD, keeping the original baseline.
        drops = flux[i] - dev * w[i, j] / (1 - w[i, j])
        bad = np.argmin(drops)
        h = np.argsort(abs(tm - tm[i]))[1]
        rank = int(np.sum(z >= z[i]))
        # Compare each AF to the other good AFs. Errors assume independent CCD noise.
        contrast = dev / e[k, j] / np.sqrt(1 - w[i, j])
        out.append(
            {
                "source_id": str(sid),
                "transit_id": "id" + str(tid[k]),
                "mode": mode,
                "btjd": tm[i],
                "n_visit": len(s),
                "n_af": len(j),
                "span_s": np.ptp(t[k, j]) * 86400.0,
                "flux_ppm": 1e6 * (flux[i] / m - 1),
                "z": z[i],
                "rank": rank,
                "p_fixed": rank / len(s),
                "af_chi2": scatter,
                "dof": len(j) - 1,
                "p_constant": chi2.sf(scatter, len(j) - 1),
                "worst_af": j[bad] + 1,
                "worst_flag": flags[k, j[bad]],
                "worst_diff_sigma": contrast[bad],
                "min_leave_one_ppm": 1e6 * (drops.min() / m - 1),
                "max_leave_one_ppm": 1e6 * (drops.max() / m - 1),
                "min_leave_one_z": (drops.min() - np.average(flux, weights=sd**-2))
                / sd[i],
                "nearest_dt_h": (tm[h] - tm[i]) * 24,
                "nearest_ppm": 1e6 * (flux[h] / m - 1),
                "next_change_sigma": (flux[i] - flux[h]) / np.hypot(sd[i], sd[h]),
            }
        )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("survey", type=Path)
    p.add_argument("--output", type=Path, default=Path("single_visit.csv"))
    args = p.parse_args()
    vet = pd.read_csv(args.survey / "results/vetting.csv")
    result = pd.DataFrame(
        [
            row
            for sid, time in PEAKS.items()
            for row in audit(args.survey, sid, time, vet)
        ]
    )
    result.to_csv(args.output, index=False, float_format="%.12g")
    print(
        result[
            [
                "source_id",
                "mode",
                "n_visit",
                "rank",
                "p_fixed",
                "z",
                "p_constant",
                "min_leave_one_ppm",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
