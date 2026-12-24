"""Additional importance checks on the reconstructed joint posterior."""
import json

import numpy as np

from model import DIR, data
from predictive import compute
from report import sensitivity


def hip_loglike(residual, variance, orbit, jitter, fraction):
    """Fraction of extra *variance* common to all scans in a satellite orbit."""
    diagonal = variance + (1 - fraction) * jitter[:, None] ** 2
    w = 1 / diagonal
    v = fraction * jitter ** 2
    score = (w * residual ** 2 + np.log(diagonal)).sum(axis=1)
    for k in np.unique(orbit):
        use = orbit == k
        u = (w[:, use] * residual[:, use]).sum(axis=1)
        scale = 1 + v * w[:, use].sum(axis=1)
        score += np.log(scale) - v * u ** 2 / scale
    return -0.5 * score


def main():
    rows, meta, _ = data()
    hip = rows[:, 1] == 2
    variance = rows[hip, 3] ** 2
    orbit = rows[hip, 4]
    folder = DIR / "shared"
    with np.load(folder / "joint_draws.npz") as z:
        draws = {k: z[k] for k in z.files}
    residual = []
    for first in range(0, len(draws["J_Hip"]), 150):
        d = {k: x[first : first + 150] for k, x in draws.items()}
        _, r = compute(rows, meta, d)
        residual.append(r[:, hip])
    r = np.vstack(residual)
    j = draws["J_Hip"]
    scores = {}
    for fraction in [0.0, 0.5, 1.0]:
        ll = hip_loglike(r, variance, orbit, j, fraction)
        # Check against direct covariance determinants and quadratic forms.
        for i in [0, len(j) // 2, -1]:
            cov = np.diag(variance + (1 - fraction) * j[i] ** 2)
            cov += fraction * j[i] ** 2 * np.equal.outer(orbit, orbit)
            q = np.linalg.slogdet(cov)[1] + r[i] @ np.linalg.solve(cov, r[i])
            np.testing.assert_allclose(ll[i], -0.5 * q, rtol=1e-12)
        if fraction == 0:
            base = ll
        scores[f"hip_shared_{fraction:g}"] = sensitivity(draws, ll - base)
    scores["flat_i_b"] = sensitivity(draws, -np.log(np.sin(np.deg2rad(draws["i_b"]))))
    (folder / "robustness.json").write_text(json.dumps(scores, indent=2, allow_nan=False) + "\n")
    for name, s in scores.items():
        print(name, "weight ESS", round(s["weight_ess"]), "max weight", round(s["max_weight"], 5))
        print(
            {k: np.round(s[k][1:4], 3) for k in ["P_C", "i_C", "m_C", "i_b", "m_b", "mutual"]},
            "P(mutual>90)",
            round(s["mutual_gt90"], 4),
        )


if __name__ == "__main__":
    main()
