"""Withhold the Hipparcos and SPHERE data together, retaining the shared covariance."""
import json
import numpy as np
from secular import OUT, take, sha
from imaging import sky, pa, q, IMAGE_JD, PA, SIG_T, RHO
from astrometry import projected, DIR
from gravity import arrays
from model import REFERENCE


def contrast(residual, hip_error, pa_error):
    """Remove the linear correlation of the two predictions along the allowed orbit."""
    V = np.cov(residual.T)
    slope = V[0, 1] / V[1, 1]
    delta = residual[:, 0] - slope * residual[:, 1]
    noise = np.hypot(hip_error, slope * pa_error)
    total = np.hypot(noise, delta.std(ddof=1))
    return dict(
        slope_mas_deg=float(slope),
        contrast_mas=q(delta),
        formal_noise_mas=float(noise),
        predictive_sd_mas=float(total),
        correlation=float(np.corrcoef(residual.T)[0, 1]),
        mean_mas=float(delta.mean()),
        model_sd_mas=float(delta.std(ddof=1)),
        hip_sd_mas=float(hip_error),
        angle_sd_deg=float(pa_error),
        within_2_errors_both=int(
            np.all(np.abs(residual) < 2 * np.array([hip_error, pa_error]), axis=1).sum()
        ),
        within_3_errors_both=int(
            np.all(np.abs(residual) < 3 * np.array([hip_error, pa_error]), axis=1).sum()
        ),
    )


def residuals(draws, h):
    data = h[:, 2] + h[:, 5:9] @ REFERENCE[:4]
    allres = []
    for start in range(0, len(draws["star"]), 256):
        d = take(draws, slice(start, start + 256))
        p = projected(d, h[:, 0])
        allres.append(
            data - np.einsum("ijk,jk->ij", p, h[:, 5:7]) - d["parallax"][:, None] * h[:, 9]
        )
    return np.vstack(allres)


def hip_projection(h, meta, noise, orbit):
    X = h[:, 11:]
    W = np.diag(h[:, 3] ** 2 + noise ** 2) + (h[:, 4, None] == h[None, :, 4]) * orbit ** 2
    L = np.linalg.solve(W, X).T
    cov = np.linalg.inv(L @ X)
    coeff = DIR @ (cov @ L)[:2]
    np.testing.assert_allclose(coeff @ X, np.r_[DIR, 0.0, 0.0, 0.0], atol=5.0e-13)
    tv = cov[:2, :2] + np.diag(np.square(meta["tie"]["sigma"][:2]))
    return coeff, float(np.sqrt(DIR @ tv @ DIR))


def compute():
    src = OUT / "anchor2/joint_draws.npz"
    with np.load(src) as z:
        d = {k: z[k] for k in z.files}
    rows, meta, _ = arrays()
    h = rows[rows[:, 1] == 2]
    res = residuals(d, h)
    difference = (np.rad2deg(PA) - pa(sky(d, IMAGE_JD)) + 180.0) % 360.0 - 180.0
    assert np.max(np.abs(difference)) < 90.0
    sigma = np.rad2deg(SIG_T / RHO)
    base = dict(
        n=len(difference),
        source=sha(src),
        i_C=q(d["i_C"]),
        m_C=q(d["m_C"]),
        P_C=q(d["P_C"]),
        e_C=q(d["e_C"]),
        frac_i_C_above_90=float(np.mean(d["i_C"] > 90)),
        delta_pa=q(difference),
        checks={},
    )
    for noise, orbit in [(1.2, 0.0), (3.0, 0.0), (1.2, 4.0)]:
        w, sd = hip_projection(h, meta, noise, orbit)
        hip = res @ w
        result = dict(delta_hip=q(hip))
        for j, year in enumerate(["2015", "2016"]):
            pair = np.column_stack((hip, difference[:, j]))
            result[year] = contrast(pair, sd, sigma[j])
        base["checks"][f"scan_{noise}_orbit_{orbit}"] = result
        if noise == 1.2 and orbit == 0:
            np.savez_compressed(OUT / "prediction_residuals.npz", hip=hip, delta_pa=difference)
    return base


def main():
    result = compute()
    (OUT / "joint_prediction.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print("inclination", result["i_C"], "fraction above 90", result["frac_i_C_above_90"])
    for k, v in result["checks"].items():
        print(k, v["2016"])


if __name__ == "__main__":
    main()
