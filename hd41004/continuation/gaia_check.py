"""Independent local DR3 catalogue cross-check and scan-set sensitivity.

The second scan file contains forecast samples. Treat one time cluster as a
single possible visit. Neither input identifies Gaia's accepted observations.
"""
import argparse
import csv
from pathlib import Path

import erfa
import numpy as np

import binary as b
import forecast as f
import hgca
import hgca_blend as image

DEFAULT = b.DEFAULT.parents[2] / "periodogram/data/nasa"
PARAM = f"param_{hgca.GAIA}.csv"
GOST = f"GOST_{hgca.GAIA}.csv"
NAMES = ["ra", "dec", "parallax", "pmra", "pmdec"]


def source(folder, other):
    with (other / PARAM).open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1 or rows[0]["dr3_source_id"] != str(hgca.GAIA):
        raise ValueError("Wrong source in DR3 parameter file")
    r = rows[0]
    with (folder / hgca.HG).open() as stream:
        names = stream.readline().split()
        g = next(dict(zip(names, row.split())) for row in stream if row.split()[-1] == "GDR3")
    if g["ID"] != r["dr3_source_id"] or r["dr3_astrometric_params_solved"] != "31":
        raise ValueError("Check full-width source ID and solution type")
    if any(abs(float(r["dr3_" + k]) - float(g[k])) > 1.0e-7 for k in NAMES):
        raise ValueError("Astrometric parameters differ across imports")
    return r


def alternate(other):
    with (other / GOST).open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows or any(r["gdr3id"] != str(hgca.GAIA) for r in rows):
        raise ValueError("Wrong source in second scan table")
    x = np.array(
        [[float(r[k]) for k in ("tdb_bjd", "scan_angle", "parallax_factor_al")] for r in rows]
    )
    x = x[x[:, 0].argsort()]
    if not np.all(np.isfinite(x)) or x[0, 0] < 2456863.9375 or x[-1, 0] > 2457901.86389:
        raise ValueError("Incomplete rows or visits outside the DR3 interval")
    groups = np.split(x, np.flatnonzero(np.diff(x[:, 0]) > 0.01) + 1)
    if max(np.ptp(group[:, 0]) for group in groups) > 0.003:
        raise ValueError("Check visit grouping")
    jd = np.array([np.median(group[:, 0]) for group in groups])
    angle = np.array([np.angle(np.mean(np.exp(1j * np.deg2rad(group[:, 1])))) for group in groups])
    pf = np.array([np.median(group[:, 2]) for group in groups])
    return (jd, np.sin(angle), np.cos(angle), pf, np.ones_like(jd)), len(rows)


def correlation_check(g, r):
    # Compare the unweighted design with the source's formal correlations.
    # No fitting or data selection is based on this diagnostic.
    M = hgca.projection(*g, np.array([2016.0, 2016.0]))
    C = M @ M.T
    d = np.sqrt(np.diag(C))
    corr = C / np.outer(d, d)
    z = [
        corr[i, j] - float(r["dr3_" + a + "_" + bname + "_corr"])
        for i, a in enumerate(NAMES)
        for j, bname in enumerate(NAMES)
        if j > i
    ]
    return dict(
        rms_difference_10corr=float(np.sqrt(np.mean(np.square(z)))),
        pmra_pmdec_corr=float(corr[3, 4]),
    )


def run(folder, other, catalogue, base, out):
    r = source(folder, other)
    e, _ = hgca.matching(catalogue, folder / hgca.HG)
    h, original, _ = hgca.designs(folder, e)
    g, n = alternate(other)
    ra, dec = np.deg2rad([float(r["dr3_ra"]), float(r["dr3_dec"])])
    east = np.array([-np.sin(ra), np.cos(ra), 0.0])
    north = np.cross(erfa.s2c(ra, dec), east)
    xyz = erfa.epv00(2451545.0, g[0] - 2451545.0)[1]["p"]
    pf = -((xyz @ east) * g[1] + (xyz @ north) * g[2])
    corr = np.corrcoef(pf, g[3])[0, 1]
    delta = abs(original[0][:, None] - g[0][None, :]) * 86400
    ix = np.argmin(delta, axis=1)
    if corr < 0.999 or np.max(delta.min(axis=1)) > 60 or len(np.unique(ix)) != len(ix):
        raise ValueError("Check scan parity, visit matching, and time scales")
    out.mkdir(parents=True, exist_ok=True)
    cases = {"original": original, "matched": tuple(col[ix] for col in g), "alternate": g}
    info = dict(
        input_sha256=b.provenance(
            [other / PARAM, other / GOST, folder / hgca.HG, folder / hgca.GOST]
        ),
        source=r["dr3_source_id"],
        dr3_ruwe=float(r["dr3_ruwe"]),
        dr3_astrometric_params_solved=int(r["dr3_astrometric_params_solved"]),
        dr3_pmra_pmdec_corr=float(r["dr3_pmra_pmdec_corr"]),
        dr3_has_epoch_rv=r["dr3_has_epoch_rv"],
        dr3_has_epoch_photometry=r["dr3_has_epoch_photometry"],
        samples=n,
        groups=len(g[0]),
        matched=len(ix),
        max_time_difference_s=delta.min(axis=1).max(),
        parallax_factor_corr=corr,
        design={key: correlation_check(v, r) for key, v in cases.items()},
    )
    print(
        info["dr3_ruwe"],
        info["samples"],
        info["groups"],
        info["matched"],
        info["design"],
        flush=True,
    )
    solutions = hgca.bank(base, out)
    gt, ht = hgca.epoch(e, "gaia"), hgca.epoch(e, "hip")
    H = hgca.projection(*h, ht)
    table = []
    for case, design in cases.items():
        rng = np.random.default_rng(541)
        xy = [
            np.array([[8.5], [5.5]]) + rng.uniform(-0.5, 0.5, (2, len(design[0])))
            for _ in range(12)
        ]
        G = hgca.projection(*design, gt)
        R = G[3:5] - G[:2] / (gt - ht)[:, None]
        for label in [
            "scan_primary_fixed",
            "scan_primary_free",
            "scan_primary_moderate",
            "scan_primary_long",
        ]:
            x = b.unpack(solutions[label])
            v = hgca.components(
                H @ hgca.responses(x, h), G @ hgca.responses(x, design), gt - ht, 0.0, 0.0
            ).sum(axis=1)
            sep = image.separation(x, design)
            for q in f.RATIOS:
                # Only the single-source result is needed for this sensitivity.
                shifts = [R @ next(image.image_offsets(c, sep, q, False))[1] for c in xy]
                bias = np.median(shifts, axis=0)
                table.append(
                    dict(
                        scan_set=case,
                        n_visits=len(design[0]),
                        orbit=label,
                        B_over_A=q,
                        pred_east=v[0],
                        pred_north=v[1],
                        delta_east_masyr=bias[0],
                        delta_north_masyr=bias[1],
                    )
                )
                if label == "scan_primary_fixed" and q == 0.05625:
                    print(case, v, bias, flush=True)
    b.save_json(out / "gaia_quality.json", info)
    b.write_table(out / "gaia_sampling.tsv", table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--other", type=Path, default=DEFAULT)
    cli.add_argument("--hgca", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.other, args.hgca or args.data.parents[1] / hgca.NAME, args.base, args.out)
