"""Check the information in Hipparcos-2 scans at frozen HD 41004 solutions.

The scan projection follows the workspace hip2 abscissa convention. These
are conditional comparisons on the same star, not an independent mass fit.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

import binary as b
import sky_plan
from speckle import read_fits

FILENAME = "HD41004_hip2.abs"
REF = 2451545.0 + (1991.25 - 2000) * b.YEAR


def load_scans(file):
    data = np.genfromtxt(file, names=True)
    if data.dtype.names != ("BJD", "IORB", "EPOCH", "PARF", "CPSI", "SPSI", "RES", "SRES"):
        raise ValueError("Check Hipparcos-2 column order and units")
    if any(not np.isfinite(data[k]).all() for k in data.dtype.names):
        raise ValueError("Non-finite abscissa data")
    good = data[data["SRES"] > 0]
    if np.max(abs(good["CPSI"] ** 2 + good["SPSI"] ** 2 - 1)) > 0.0002:
        raise ValueError("Scan directions do not have unit length")
    if np.max(abs(good["BJD"] - (REF + b.YEAR * good["EPOCH"]))) > 1:
        raise ValueError("Check Hipparcos epoch convention")
    return good, len(data) - len(good)


def projector(scan, rho):
    c, s, p, t = (scan[k] for k in ("CPSI", "SPSI", "PARF", "EPOCH"))
    H = np.column_stack([c, s, p, c * t, s * t])
    e = scan["SRES"]
    orbit = scan["IORB"]
    corr = (1 - rho) * np.eye(len(scan)) + rho * (orbit[:, None] == orbit[None, :])
    L = np.linalg.cholesky(e[:, None] * corr * e[None, :])
    W = solve_triangular(L, np.eye(len(scan)), lower=True)
    A = W @ H
    if np.linalg.matrix_rank(A) != 5:
        raise ValueError("Insufficient scan diversity")
    fit = np.linalg.lstsq(A, W @ scan["RES"], rcond=None)[0]
    Q = np.linalg.qr(A, mode="complete")[0][:, 5:]
    return Q.T @ W, fit, H


def templates(scan, x, beta):
    jd = REF + b.YEAR * scan["EPOCH"]
    proj = np.array([scan["CPSI"], scan["SPSI"]])
    relative = b.outer(jd, x, 1.1, 25.17)[0]
    reflex = b.reflex(jd, x[6:])
    outer = 25.17 * (beta - 0.4 / 1.1) * np.sum(proj * relative, axis=0)
    inner = 25.17 * (1 - beta) * np.sum(proj * reflex, axis=0)
    return outer, inner


def run(data, base, out):
    source = data / FILENAME
    scan, rejected = load_scans(source)
    profiles = read_fits(out / "inclination.tsv")
    fits = sky_plan.fit_set(base, out)
    for r in profiles:
        if float(r["folded_deg"]) == 90:
            fits[r["test"] + "_edge"] = r
    checks = [
        ("student_fixed", "student_edge"),
        ("student_link_fixed", "student_link_edge"),
        ("original_high", "original_moderate"),
        ("student_fixed", "student_free"),
        ("student_link_fixed", "student_link_free"),
    ]
    # Hipparcos I/239, HIP 28393, dHp = 3.68 mag. Sensitivity assumption only.
    light = 1 / (1 + 10 ** (0.4 * 3.68))
    details = []
    tests = []
    null = []
    for rho in (0.0, 0.5):
        P, fit, H = projector(scan, rho)
        y = P @ scan["RES"]
        null.append(
            dict(
                within_orbit_rho=rho,
                delta_5p=fit.tolist(),
                chi2=y @ y,
                normalized_rms=np.sqrt((y @ y) / len(y)),
                n_contrasts=len(y),
            )
        )
        if rho == 0 and np.max(np.abs(fit)) > 0.03:
            raise ValueError("Inspect possible Hipparcos abscissa misalignment")
        for response, beta in [("primary", 0.0), ("flux_weighted", light)]:
            pred = {}
            for name, row in fits.items():
                outer, inner = templates(scan, b.unpack(row), beta)
                wide = P @ outer
                planet = P @ inner
                full = wide + planet
                score = np.sum((y - full) ** 2)
                pred[name] = (full, score)
                details.append(
                    dict(
                        within_orbit_rho=rho,
                        response=response,
                        orbit=name,
                        inner_norm=np.linalg.norm(planet),
                        outer_norm=np.linalg.norm(wide),
                        total_norm=np.linalg.norm(full),
                        delta_chi2_vs_5p=score - y @ y,
                        delta_chi2_vs_outer=score - np.sum((y - wide) ** 2),
                    )
                )
            for left, right in checks:
                d = pred[left][0] - pred[right][0]
                tests.append(
                    dict(
                        within_orbit_rho=rho,
                        response=response,
                        first=left,
                        second=right,
                        separation_norm=np.linalg.norm(d),
                        delta_chi2_first_minus_second=pred[left][1] - pred[right][1],
                    )
                )
    b.write_table(out / "hipparcos_templates.tsv", details)
    b.write_table(out / "hipparcos_contrasts.tsv", tests)
    b.save_json(
        out / "hipparcos.json",
        dict(
            input_sha256=b.provenance(
                [
                    source,
                    out / "inclination.tsv",
                    out / "augmented_fits.tsv",
                    base / "fixed.tsv",
                    base / "free.tsv",
                ]
            ),
            accepted=len(scan),
            rejected=rejected,
            distinct_orbits=len(np.unique(scan["IORB"])),
            median_sigma_mas=np.median(scan["SRES"]),
            epoch_range_Jyr=(scan["EPOCH"][[0, -1]] + 1991.25).tolist(),
            max_abs_time_difference_d=np.max(abs(scan["BJD"] - (REF + b.YEAR * scan["EPOCH"]))),
            flux_fraction_B=light,
            order_5p=["east_mas", "north_mas", "plx_mas", "east_masyr", "north_masyr"],
            null=null,
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.base, args.out)
