"""Predict the quadratic bias before fitting any planetary displacement."""
import numpy as np
from observations import b, read, OUT
from predict import observed, design
from gaia_fit import rms, export_table
from scan_bias import designs, acceleration, residuals, split


def read_bias(d):
    rows = read("blend_shifts.tsv")
    np.testing.assert_array_equal([r["transit_id"] for r in rows], d["transit_id"])
    return {key: np.array([float(r[key]) for r in rows]) for key in rows[0] if key != "transit_id"}


def run():
    d = observed()
    shifts = read_bias(d)
    g = d["group"]
    y = d["gaia"]
    empirical = d["empirical"]
    measured = y - empirical
    result = []
    for label, X in designs(d):
        if label not in ("base", "harmonic3", "harmonic5", "harmonic7", "separation5"):
            continue
        P = np.linalg.pinv(X)
        R = np.eye(len(y)) - X @ P
        H = R @ measured
        folds = list(split(d, "group"))
        for key, z in [("measured", measured), *shifts.items()]:
            a, se = acceleration(X, np.c_[y, z, y - z], g)
            e, _ = residuals(X, y - z, folds)
            result.append(
                dict(
                    basis=label,
                    source=key,
                    release_acc=a[0],
                    bias_acc=a[1],
                    residual_acc=a[2],
                    residual_cr1_se=se[2],
                    bias_rms=rms(z),
                    after_projection_rms=rms(R @ z),
                    shift_corr=np.corrcoef(z, measured)[0, 1],
                    discrepancy_rms=rms(measured - z),
                    projected_corr=np.corrcoef(R @ z, H)[0, 1],
                    projected_discrepancy_rms=rms(H - R @ z),
                    held_after_subtraction=rms(e),
                )
            )
    b.write_table(OUT / "blend_acceleration.tsv", result)
    # Exact acceleration contributions in the default reference model.
    u = np.array([104.382, -252.513])
    a = 2 * (u / np.linalg.norm(u)) @ np.linalg.pinv(design(d))[6:8]
    terms = dict(
        transit_id=d["transit_id"],
        group=g,
        weight=a,
        measured=measured,
        measured_contribution=a * measured,
    )
    for key in ("central_analytic", "central_empirical", "central_corrected"):
        terms[key] = a * shifts[key]
    export_table("acceleration_weights.tsv", terms)
    for r in result:
        if r["basis"] == "harmonic3" or r["source"] == "central_analytic":
            print(
                r["basis"],
                r["source"],
                np.round(
                    [r[k] for k in ("bias_acc", "projected_corr", "held_after_subtraction")], 4
                ),
            )


if __name__ == "__main__":
    run()
