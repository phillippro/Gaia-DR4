"""Posterior predictive positions, angular conflict and a future imaging discriminant."""
import csv
import json
import numpy as np
from scipy.special import ndtr
from astropy.time import Time
from secular import OUT, MJ
from variants import draws
from orbits import kepler
from gravity import XY, DATES
from joint import IMAGE_JD, RHO, PA, SIG_T

CASES = ["global", "nohip", "nosp"]
DATES_FUTURE = [
    "2026-12-31",
    "2027-07-15",
    "2027-09-15",
    "2027-11-15",
    "2028-09-15",
    "2029-09-15",
    "2030-09-15",
    "2032-09-15",
]
PCTS = [0.025, 0.16, 0.50, 0.84, 0.975]
TANGENT = np.array([XY[0, 1], -XY[0, 0]]) / np.linalg.norm(XY[0])
# One at a time. The reductions of the same observation have shared errors.
IMAGES = [
    ("YH", 0, 513, 6, 41.2, 0.6),
    ("H2", 1, 535, 3, 41.3, 0.4),
    ("H2-H3", 1, 533, 3, 42.0, 0.4),
    ("YJ", 1, 528, 5, 41.1, 0.4),
]


def q(x):
    return np.quantile(x, PCTS, axis=0).tolist()


def sky(d, jd):
    b = kepler(d, "b", jd)[:, :, :2]
    c = kepler(d, "C", jd)[:, :, :2]
    # The primary's displacement relative to inner barycentre is negative.
    fb = d["m_b"] / (d["star"] * MJ + d["m_b"])
    rel = c + b * fb[:, None, None]
    return rel[:, :, ::-1] * d["parallax"][:, None, None]


def pa(p):
    return np.rad2deg(np.arctan2(p[..., 0], p[..., 1])) % 360


def comparison(d):
    pos = sky(d, IMAGE_JD)
    angles = pa(pos)
    radii = np.linalg.norm(pos, axis=2)
    result = {}
    for name, j, r, s, a, sig in IMAGES:
        tang = np.array([np.cos(np.deg2rad(a)), -np.sin(np.deg2rad(a))])
        delta = a - angles[:, j]
        error = r - radii[:, j]
        result[name] = dict(
            observed_angle=a,
            pa_sd=sig,
            predicted_angle=q(angles[:, j]),
            predicted_sep=q(radii[:, j]),
            delta_angle=q(delta),
            delta_radius_mas=q(error),
            delta_tangent_mas=q(-pos[:, j] @ tang),
            predictive_scale_PA=float(delta.mean() / np.hypot(delta.std(), sig)),
            predictive_scale_radius=float(error.mean() / np.hypot(error.std(), s)),
        )
    # Predictive covariance includes the cross-epoch correlation from the shared
    # orbit and independent published PA errors. A common PA shift changes both.
    delta = np.rad2deg(PA) - angles
    cov = np.cov(delta.T) + np.diag(np.rad2deg(SIG_T / RHO) ** 2)
    iv = np.linalg.inv(cov)
    one = np.ones(2)
    offset = float(one @ iv @ delta.mean(0) / iv.sum())
    residual = delta.mean(0) - offset
    result["combined"] = dict(
        mean_delta=delta.mean(0).tolist(),
        cov=cov.tolist(),
        chi2_position_angle=float(delta.mean(0) @ iv @ delta.mean(0)),
        common_angle_shift_deg=offset,
        formal_sd=float(1 / np.sqrt(iv.sum())),
        chi2_after_common_shift=float(residual @ iv @ residual),
        change_2016_minus_2015=q(angles[:, 1] - angles[:, 0]),
    )
    return result


def forecast(d, jd):
    xy = sky(d, jd)
    anchor = sky(d, DATES[:1])
    dx = (xy - anchor) @ TANGENT
    return xy, dx


PRECISIONS = ("0", "0.2", "1", "3")


def probability_increase(p):
    """Probability of a measured angle above the first measured GRAVITY ray.

    The anchor is an observed constant. Its likelihood already conditions the
    orbital draws. A future independent, isotropic error projects to a scalar
    Gaussian of the same width on this unit tangent.
    """
    distance = (p - XY[0]) @ TANGENT
    return {
        s: float(np.mean(ndtr(distance / float(s)) if float(s) > 0 else distance > 0))
        for s in PRECISIONS
    }


def main():
    dates = Time(DATES_FUTURE, format="iso", scale="tdb").jd
    assert np.all(Time(["2015-10-08", "2016-07-20"], scale="tdb").jd == IMAGE_JD)
    result = dict(quantiles=PCTS, forecasts={}, SPHERE={}, comparison={})
    xy = {}
    with (OUT / "ephemeris.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        keys = ["east_mas", "north_mas", "rho_mas", "pa_deg", "cross_since_2024_mas"]
        writer.writerow(
            ["date_TDB", "fit"]
            + [f"{k}_{p:g}" for k in keys for p in PCTS]
            + ["corr_EN"]
            + ["p_larger_PA_sigma_" + s + "_mas" for s in PRECISIONS]
        )
        for case in CASES:
            d = draws(case)
            r = result["SPHERE"][case] = comparison(d)
            print(
                case,
                "2016 PA",
                np.round(r["H2"]["predicted_angle"], 3),
                "common offset",
                r["combined"]["common_angle_shift_deg"],
                r["combined"]["formal_sd"],
            )
            x, cross = forecast(d, dates)
            xy[case] = x
            result["forecasts"][case] = {}
            for i, day in enumerate(DATES_FUTURE):
                p = x[:, i]
                val = [p[:, 0], p[:, 1], np.linalg.norm(p, axis=1), pa(p), cross[:, i]]
                stats = dict(zip(keys, [q(v) for v in val]))
                corr = float(np.corrcoef(p.T)[0, 1])
                increase = probability_increase(p)
                result["forecasts"][case][day] = dict(
                    p_larger_PA=increase,
                    **stats,
                    cov=np.cov(p.T).tolist(),
                    corr=corr,
                    frac_positive=float(np.mean(cross[:, i] > 0)),
                )
                writer.writerow(
                    [day, case]
                    + [f"{v:.6f}" for k in keys for v in stats[k]]
                    + [f"{corr:.7f}"]
                    + [f"{increase[s]:.10g}" for s in PRECISIONS]
                )
    for case1, case2 in [("nohip", "nosp"), ("global", "nosp"), ("global", "nohip")]:
        out = result["comparison"][case1 + "_vs_" + case2] = {}
        for i, day in enumerate(DATES_FUTURE):
            a, b = xy[case1][:, i], xy[case2][:, i]
            diff = np.median(a, axis=0) - np.median(b, axis=0)
            V = np.cov(a.T) + np.cov(b.T)
            # Descriptive overlap of two independent predictive distributions.
            # No Bayes factor or probability that one model is true.
            out[day] = dict(
                delta_EN_mas=diff.tolist(),
                distance_mas=float(np.linalg.norm(diff)),
                tangent_mas=float(diff @ TANGENT),
                separation_scale={
                    str(s): float(np.sqrt(diff @ np.linalg.solve(V + 2 * s * s * np.eye(2), diff)))
                    for s in (0.2, 1.0, 3.0)
                },
            )
    print("2027 Sep", result["comparison"]["nohip_vs_nosp"]["2027-09-15"])
    (OUT / "imaging.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
