"""Test frozen solutions against the calibrated EDR3 minus long-baseline motion.

This uses the HGCA once for a diagnostic, never as an independent likelihood
on top of the Hipparcos data. Gaia scan times are forecasts. No DR4 rows.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import erfa

import binary as b
import forecast
import hip_scan as hs
import sky_plan
import speckle as sp

HIP = 28393
GAIA = 4794830231453653888
NAME = "HGCA_vEDR3.csv"
HG = "HD41004_hipgaia.hg123"
GOST = "HD41004_gost.csv"
BETA_H = 1 / (1 + 10 ** (0.4 * 3.68))
BETA_G = 0.05625 / (1 + 0.05625)


def matching(catalogue, individual):
    with catalogue.open() as stream:
        matches = [row for row in csv.DictReader(stream) if row["hip_id"] == str(HIP)]
    if len(matches) != 1:
        raise ValueError("Require the unique HGCA EDR3 counterpart for HIP 28393")
    entry = matches[0]
    with individual.open() as stream:
        names = stream.readline().split()
        rows = {r["catalog"]: r for r in (dict(zip(names, s.split())) for s in stream if s.strip())}
    return validate(entry, rows)


def validate(entry, rows):
    # The local HGCA conversion has only the low 32 bits of the Gaia ID.
    # Never use that to identify a source on its own.
    gaia = rows["GDR3"]
    if (
        int(rows["HIP"]["ID"]) != HIP
        or int(entry["hip_id"]) != HIP
        or int(gaia["ID"]) != GAIA
        or int(entry["gaia_source_id"]) not in (GAIA, GAIA % 2 ** 32)
    ):
        raise ValueError("Check HIP and exact full-width Gaia source IDs")
    for field in ["pmra", "pmdec", "parallax"]:
        if not np.isclose(float(entry[field + "_gaia"]), float(gaia[field]), rtol=0, atol=1e-5):
            raise ValueError("Gaia proper motions or parallax disagree")
    e = {
        k: float(v)
        for k, v in entry.items()
        if k not in ("radial_velocity_source", "gaia_source_id")
    }
    dpos = (
        np.array([e["gaia_ra"], e["gaia_dec"]]) - [float(gaia["ra"]), float(gaia["dec"])]
    ) * 3.6e6
    dpos[0] *= np.cos(np.radians(float(gaia["dec"])))
    dpos -= (epoch(e, "gaia") - 2016.0) * np.array([e["pmra_gaia"], e["pmdec_gaia"]])
    if not np.all(abs(dpos) < 0.05):
        raise ValueError("Inconsistent coordinates at the HGCA central epochs")
    return (
        e,
        dict(
            hip=HIP,
            gaia_id=str(GAIA),
            local_hgca_id=entry["gaia_source_id"],
            coordinate_residual_mas=dpos.tolist(),
        ),
    )


def epoch(e, suffix):
    return np.array([e["epoch_" + k + "_" + suffix] for k in ("ra", "dec")])


def measure(e):
    # Published frames already include the cross-calibration and spherical terms.
    C = np.zeros((2, 2))
    delta = np.zeros(2)
    for m, sign in [("gaia", 1), ("hg", -1)]:
        err = np.array([e["pm" + k + "_" + m + "_error"] for k in ("ra", "dec")])
        rho = e["pmra_pmdec_" + m]
        C += np.outer(err, err) * np.array([[1.0, rho], [rho, 1.0]])
        delta += sign * np.array([e["pm" + k + "_" + m] for k in ("ra", "dec")])
    score = delta @ np.linalg.solve(C, delta)
    if not np.isclose(score, e["chisq"], rtol=1.0e-5, atol=1.0e-4):
        raise ValueError("Cannot reproduce HGCA proper-motion statistic")
    return delta, C, score


def projection(jd, east, north, pf, sigma, central):
    dt = (jd - 2451545.0) / b.YEAR + 2000
    H = np.column_stack((east, north, pf, east * (dt - central[0]), north * (dt - central[1])))
    if np.linalg.matrix_rank(H) != 5:
        raise ValueError("Rank-deficient astrometric design")
    return np.linalg.pinv(H / sigma[:, None]) / sigma[None, :]


def designs(folder, e):
    scan, _ = hs.load_scans(folder / hs.FILENAME)
    hjd = hs.REF + b.YEAR * scan["EPOCH"]
    h = (hjd, scan["CPSI"], scan["SPSI"], scan["PARF"], scan["SRES"])
    _, visits = forecast.visits(folder / GOST)
    # Approximate UTC cut on the barycentric JD. No predicted visits near
    # the EDR3 boundaries, and the final May transit is on May 1.
    jd, angle, pf = visits[:, (visits[0] >= 2456863.9375) & (visits[0] < 2457901.86389)]
    g = (jd, np.sin(angle), np.cos(angle), pf, np.ones_like(pf))
    ra, dec = np.deg2rad([e["gaia_ra"], e["gaia_dec"]])
    east = np.array([-np.sin(ra), np.cos(ra), 0.0])
    north = np.cross(erfa.s2c(ra, dec), east)
    xyz = erfa.epv00(2451545.0, jd - 2451545.0)[1]["p"]
    ref = -((xyz @ east) * g[1] + (xyz @ north) * g[2])
    correlation = np.corrcoef(ref, pf)[0, 1]
    if correlation < 0.999:
        raise ValueError("GOST scan direction or parallax-factor convention differs")
    return h, g, correlation


def responses(x, design):
    t, c, s, pf, sigma = design
    # The remaining terms have the same geometry as the orbit model.
    wide = b.outer(t, x, 1.10, 25.17)[0]
    inner = b.reflex(t, x[6:])
    return 25.17 * np.stack([c * z[0] + s * z[1] for z in [wide, inner]], axis=1)


def components(hfit, gfit, interval, bh, bg):
    # Per mission, combine the outer vector and the primary reflex linearly.
    a_h = hfit * np.array([bh - 0.4 / 1.1, 1 - bh])
    a_g = gfit * np.array([bg - 0.4 / 1.1, 1 - bg])
    return a_g[..., 3:5, :] - (a_g[..., :2, :] - a_h[:2, :]) / interval[:, None]


def sample_weights(g, centres):
    A = projection(*g, centres)
    # Repeat after dropping random 20 percent subsets of nominal Gaia transits.
    rng = np.random.default_rng(41004)
    matrices = []
    for _ in range(256):
        ix = np.sort(rng.choice(len(g[0]), int(np.rint(0.8 * len(g[0]))), replace=False))
        M = np.zeros_like(A)
        M[:, ix] = projection(*(item[ix] for item in g), centres)
        matrices.append(M)
    return np.stack([A, *matrices])


def bank(base, out):
    fits = sky_plan.fit_set(base, out)
    for r in sp.read_fits(out / "inclination.tsv"):
        if float(r["folded_deg"]) == 90:
            fits[r["test"] + "_edge"] = r
    for r in sp.read_fits(out / "hip_joint.tsv") + sp.read_fits(out / "hip_refined.tsv"):
        if r["converged"] != "True":
            continue
        key = "scan_" + r["test"] + "_" + r["mode"]
        if key not in fits or float(r["deviance"]) < float(fits[key]["deviance"]):
            fits[key] = r
        if r["test"] == "primary" and r["mode"] == "free":
            sub = (
                "long"
                if float(r["P_A_d"]) >= 1300
                else "moderate"
                if float(r["K_A_mps"]) < 130
                else None
            )
            if sub:
                alt = "scan_primary_" + sub
                if alt not in fits or float(r["deviance"]) < float(fits[alt]["deviance"]):
                    fits[alt] = r
    return fits


def run(folder, catalogue, base, out):
    e, match = matching(catalogue, folder / HG)
    d, C, stat = measure(e)
    h, g, check = designs(folder, e)
    ht, gt = epoch(e, "hip"), epoch(e, "gaia")
    H = projection(*h, ht)
    G = sample_weights(g, gt)
    table = []
    for label, r in bank(base, out).items():
        x = b.unpack(r)
        hf = H @ responses(x, h)
        gf = G @ responses(x, g)
        for scenario, bh, bg in [
            ("A_A", 0.0, 0.0),
            ("blend_A", BETA_H, 0.0),
            ("A_blend", 0.0, BETA_G),
            ("blend_blend", BETA_H, BETA_G),
        ]:
            v = components(hf, gf, gt - ht, bh, bg)
            full = v.sum(axis=2)
            residual = full - d
            q = np.sum(residual * np.linalg.solve(C, residual.T).T, axis=1)
            lo, hi = np.quantile(q[1:], [0.1, 0.9])
            table.append(
                dict(
                    orbit=label,
                    response=scenario,
                    P_d=x[6],
                    K_mps=x[10],
                    outer_east=v[0, 0, 0],
                    outer_north=v[0, 1, 0],
                    reflex_east=v[0, 0, 1],
                    reflex_north=v[0, 1, 1],
                    pred_east=full[0, 0],
                    pred_north=full[0, 1],
                    resid_east=residual[0, 0],
                    resid_north=residual[0, 1],
                    discrepancy=q[0],
                    thin_p10=lo,
                    thin_p90=hi,
                )
            )
    b.write_table(out / "hgca_checks.tsv", table)
    b.save_json(
        out / "hgca.json",
        dict(
            source="Brandt 2021 HGCA EDR3, calibrated Gaia minus position-difference motion",
            match=match,
            input_sha256=b.provenance(
                [
                    catalogue,
                    folder / HG,
                    folder / GOST,
                    folder / hs.FILENAME,
                    base / "fixed.tsv",
                    base / "free.tsv",
                    *[
                        out / (k + ".tsv")
                        for k in ["inclination", "augmented_fits", "hip_joint", "hip_refined"]
                    ],
                ]
            ),
            observed_east_north_masyr=d.tolist(),
            covariance=C.tolist(),
            null_chi2=stat,
            catalogue_chi2=e["chisq"],
            hip_epochs=ht.tolist(),
            gaia_epochs=gt.tolist(),
            hip_scans=H.shape[1],
            gost_nominal=G.shape[2],
            pf_earth_check=check,
            thin_trials=len(G) - 1,
            nominal_b_fractions=[BETA_H, BETA_G],
        ),
    )
    print("Match", match, "Observed", d, "chi2", stat, "nominal visits", G.shape[2])
    for r in table:
        if r["response"] == "A_A":
            print(
                r["orbit"],
                *(
                    round(r[k], 3)
                    for k in ["pred_east", "pred_north", "discrepancy", "thin_p10", "thin_p90"]
                )
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hgca", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.hgca or args.data.parents[1] / NAME, args.base, args.out)
