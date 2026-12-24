"""Image simulations for possible proper-motion biases in a blended EDR3 fit."""
import argparse
from pathlib import Path

import numpy as np

import binary as b
import forecast as f
import hgca


def separation(x, g):
    jd, east, north, _, _ = g
    angle = np.arctan2(east, north)
    rel = b.outer(jd, x, 1.1, 25.17)[0] - b.reflex(jd, x[6:])
    return f.scan(25.17 * rel, angle) / f.SCALE


def image_offsets(center, sep, q, mismatch):
    primary = f.psf(center, mismatch)[0]
    secondary = f.psf(center + sep, mismatch)[0]
    full = primary + q * secondary
    # The control measures the shift due to isolated-source shape mismatch.
    single_A = f.fit_window(primary, center, sep, 0.0)
    for fit, qfit in [("single", 0.0), ("fixed_pair", 0.05625), ("known_pair", q)]:
        measured = f.fit_window(full, center, sep, qfit)
        yield fit, (measured[0] - single_A[0]) * f.SCALE[0, 0]


def run(folder, catalogue, base, out):
    e, _ = hgca.matching(catalogue, folder / hgca.HG)
    _, g, _ = hgca.designs(folder, e)
    dt = hgca.epoch(e, "gaia") - hgca.epoch(e, "hip")
    G = hgca.sample_weights(g, hgca.epoch(e, "gaia"))
    # A Gaia displacement biases both the mission and the long-baseline motion.
    R = G[:, 3:5, :] - G[:, :2, :] / dt[:, None]
    x0 = hgca.bank(base, out)
    rng = np.random.default_rng(541)
    shape = (2, len(g[0]))
    n = 12
    centers = [np.array([[8.5], [5.5]]) + rng.uniform(-0.5, 0.5, shape) for _ in range(n)]
    tables = []
    for label in [
        "scan_primary_fixed",
        "scan_primary_free",
        "scan_primary_moderate",
        "scan_primary_long",
    ]:
        x = b.unpack(x0[label])
        sep = separation(x, g)
        for mismatch in [False, True]:
            for q in f.RATIOS:
                offsets = [dict(image_offsets(c, sep, q, mismatch)) for c in centers]
                for method in offsets[0]:
                    biases = np.stack([v[method] for v in offsets])
                    shift = np.einsum("ijk,lk->lij", R, biases)
                    typical = np.median(shift[:, 0, :], axis=0)
                    thin = shift[:, 1:, :].reshape(-1, 2)
                    lo, hi = np.quantile(thin, [0.1, 0.9], axis=0)
                    tables.append(
                        dict(
                            orbit=label,
                            psf="wider" if mismatch else "matched",
                            B_over_A=q,
                            model=method,
                            n_centers=n,
                            al_rms_mas=np.sqrt(np.mean(biases ** 2)),
                            delta_east_masyr=typical[0],
                            delta_north_masyr=typical[1],
                            thin_east_p10=lo[0],
                            thin_east_p90=hi[0],
                            thin_north_p10=lo[1],
                            thin_north_p90=hi[1],
                        )
                    )
                    if label == "scan_primary_fixed" and method != "known_pair":
                        print(
                            label,
                            mismatch,
                            q,
                            method,
                            np.round(typical, 4),
                            np.round([lo, hi], 3).tolist(),
                            flush=True,
                        )
    b.write_table(out / "hgca_blend.tsv", tables)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hgca", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.hgca or args.data.parents[1] / hgca.NAME, args.base, args.out)
