"""Run the Letter's single-gate example, then exercise a two-gate export.

The first example uses τ Ceti's 59 measured visits. It never changes them.
The optional export demonstration uses only simulated observations and a
known two-gate population. Never apply the synthetic prior to a real star.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from gaia_al import (
    constrained_offset,
    load_visits,
    orbital_terms,
    projected_track,
    rows,
    six_models,
    weighted_cosine,
)

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "uniform" / "results"


def tau_example():
    d = load_visits(rows(RESULTS / "tau_visits.tsv"))
    track = projected_track(
        orbital_terms(d, 385.2), *np.radians([48.0, 60.0, 311.0]), axis=590.0
    )
    region = int(d.sid) >> 59
    train = [
        z
        for z in rows(RESULTS / "field.tsv")
        if z["band"] == "3-4" and int(z["region"]) != region
    ]
    if any(z["source_id"] == d.sid for z in train):
        raise ValueError("Target present among training stars")
    offsets = np.array([float(z["offset"]) for z in train])
    m = np.median(offsets)
    w = 1.4826 * np.median(abs(offsets - m))
    overlap = weighted_cosine(d.X, track, sigma=d.sigma)
    fit = six_models(d, track)
    answer = {}
    print("Tau Ceti   |   observed visits   |   fixed 385.2-day shape")
    print(f"{len(d.t)} visits, {len(train)} training stars outside the target region")
    print(
        f"Signed cosine {overlap['C']:.4f}, free-offset information loss {100*overlap['common_power_loss']:.1f}%"
    )
    print(f"Comparison prediction {m:.2f} uas, working width {w:.2f} uas")
    print("Model                              fitted scale   information lost")
    for key, name, center, width in [
        ("base", "Five sky terms", 0.0, 0.0),
        ("exact", "Exact subtraction, illustration", m, 0.0),
        ("prior", "External Gaussian constraint", m, w),
        ("zero", "Same width centered at zero", 0.0, w),
    ]:
        res = constrained_offset(d.X, d.y, track, center, width, sigma=d.sigma)
        answer[key] = res["scale"]
        print(
            f"{name:33} {answer[key]:11.4f} {100*res['fractional_information_loss']:17.1f}%"
        )
    answer["free"] = fit["models"]["M4"]["orbit_coefficients"][0]
    print(
        f"{'Unrestricted AL constant':33} {answer['free']:11.4f} {100*overlap['common_power_loss']:17.1f}%"
    )
    print("One unit of scale is the published 590 uas. These fits measure sensitivity.")
    np.testing.assert_allclose(
        list(answer.values()), [0.8750, 0.5620, 0.7363, 0.7801, 0.7647], atol=0.00006
    )
    return answer


def simulated_export(directory):
    """Create a reproducible two-gate fixture and verify its exported covariance."""
    directory = Path(directory).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    zfile = directory / "adjusted.npz"
    table = directory / "synthetic_visits.tsv"
    prior = directory / "synthetic_prior.json"
    rng = np.random.default_rng(731240)
    n = 72
    t = np.sort(rng.uniform(-880, 880, size=n))
    theta = rng.uniform(-np.pi, np.pi, size=n)
    east, north = np.sin(theta), np.cos(theta)
    phase = 2 * np.pi * t / 365.25
    pf = east * np.sin(phase) + 0.5 * north * np.cos(phase)
    sigma = rng.uniform(65, 95, n)
    # The example has a known offset distribution, including correlations.
    # Estimate its moments on simulated independent calibrators.
    levels = np.array([-105.0, 47.0])
    V = np.array([[625.0, 180.0], [180.0, 400.0]])
    train = rng.multivariate_normal(levels, V, size=512)
    m, cov = train.mean(0), np.cov(train.T)
    test = rng.multivariate_normal(levels, V, size=4096)
    distance = np.sum(np.linalg.solve(cov, (test - m).T).T * (test - m), axis=1)
    cover = np.mean(distance <= -2 * np.log(0.05))  # chi-squared with two degrees of freedom
    if not 0.92 <= cover <= 0.98:
        raise ValueError("Synthetic predictive coverage failed")
    share = np.tile([1.0, 0.0, 0.65], n // 3)
    Z = np.column_stack((share, 1 - share))
    y = Z @ rng.multivariate_normal(levels, V) + sigma * rng.standard_normal(n)
    with table.open("x", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "source_id transit_id group t_day east north pf al_uas sigma_uas gate_weights".split()
        )
        for i in range(n):
            writer.writerow(
                [
                    "demo-simulated",
                    i,
                    i // 3,
                    t[i],
                    east[i],
                    north[i],
                    pf[i],
                    y[i],
                    sigma[i],
                    ("8", "9", "8:0.65,9:0.35")[i % 3],
                ]
            )
    ref = dict(
        source_id="demo-simulated",
        gates=[8, 9],
        training_ids=[f"synthetic-{k}" for k in range(len(train))],
        mean_uas=m.tolist(),
        predictive_cov_uas2=cov.tolist(),
        visit_estimator="weighted",
        validated_for_target=True,
    )
    prior.write_text(json.dumps(ref, indent=2) + "\n")
    args = [
        sys.executable,
        "-B",
        str(HERE / "gaia_al.py"),
        str(table),
        "--period",
        "385.2",
        "--prior",
        str(prior),
        "--export",
        str(zfile),
    ]
    response = json.loads(subprocess.check_output(args, text=True))
    (directory / "models.json").write_text(json.dumps(response, indent=2) + "\n")
    with np.load(zfile, allow_pickle=False) as data:
        mean = data["mean_adjusted_uas"]
        effective = data["effective_cov_uas2"]
        np.testing.assert_allclose(data["original_al_uas"], y)
        np.testing.assert_allclose(mean, y - Z @ m)
        np.testing.assert_allclose(effective, np.diag(sigma ** 2) + Z @ cov @ Z.T)
        np.testing.assert_allclose(data["gate_shares"], Z)
        # Independently fit with explicit gate coefficients and Gaussian prior rows.
        def augmented(A):
            k = A.shape[1]
            top = np.column_stack((A, Z)) / sigma[:, None]
            L = np.linalg.cholesky(cov)
            bot = np.c_[np.zeros((2, k)), np.linalg.solve(L, np.eye(2))]
            rhs = np.r_[y / sigma, np.linalg.solve(L, m)]
            mat = np.r_[top, bot]
            coef = np.linalg.lstsq(mat, rhs, rcond=None)[0]
            return np.sum((mat @ coef - rhs) ** 2)

        sky = data["sky_design"]
        alt = np.c_[sky, data["trial_columns"]]
        np.testing.assert_allclose(
            augmented(sky) - augmented(alt), response["external"]["delta_chi2"], atol=1.0e-8
        )
    print("\nSynthetic data only   |   two gates including mixed visits")
    print(f"95% predictive ellipse contains {100*cover:.1f}% of independent simulated stars")
    print("Verified the adjusted visits, full covariance and matched orbit comparison.")
    return float(cover)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--demo-dir", type=Path, help="Write a new folder of synthetic files.")
    cli.add_argument(
        "--self-test",
        action="store_true",
        help="Check the synthetic export in a temporary folder.",
    )
    args = cli.parse_args()
    tau_example()
    if args.demo_dir is not None:
        simulated_export(args.demo_dir)
        print("Synthetic files written to", args.demo_dir)
    elif args.self_test:
        with tempfile.TemporaryDirectory() as tmp:
            simulated_export(Path(tmp) / "test")
