"""How large would a specified missing signal have to be?

These are linear sensitivity calculations, not fits for a new companion.
Fit the existing physical and linear nuisance parameters to absorb a test
signal in the data excluding Hipparcos, then project its remaining effect
into the 1991 position. No residual minimization over candidate periods.
"""
import json
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import nnls
from secular import OUT, GM, MJ, subset, take, load
from orbits import barycentric
from gravity import arrays
from response import matrix

PERIODS = np.array([4.0, 6.0, 8.0, 10.0, 12.0, 15.0, 18.0, 25.0, 35.0])
# Orbital periods are illustrative. No dynamical stability assumption.


def design(rows, d):
    rv, g, h, img = [rows[:, 1] == k for k in range(4)]
    x = rows[:, 5:7]
    t = (rows[:, 0] - 2451545.0) / 365.25 - 17.5
    # A hidden circular face-on component is assumed to displace the primary,
    # so its displacement enters with the opposite sign in the relative imaging.
    scale = np.where(img, -1.0, 1.0)
    arr = []
    for sign in (1.0, -1.0):
        for P in PERIODS:
            angle = sign * 2 * np.pi * t / P
            c, s = np.cos(angle), np.sin(angle)
            arr.extend([scale * (x[:, 0] * c + x[:, 1] * s), scale * (-x[:, 0] * s + x[:, 1] * c)])
    # Flux fraction multiplying the A to C separation, one value per mission.
    states = barycentric(d, rows[:, 0])[0]
    rel = (states[:, 2, :2] - states[:, 0, :2])[:, ::-1] * d["parallax"][0]
    al = np.sum(rel * x, axis=1)
    arr.extend([al * g, al * h])
    # A purely instrumental Gaia proper-motion drift, if either coordinate is biased.
    arr.extend([x[:, 0] * t * g, x[:, 1] * t * g])
    return np.column_stack(arr)


def single(rows, meta, d, target):
    h = rows[:, 1] == 2
    A, W = matrix(d, rows, meta["n_rv"])
    test = design(rows, d)
    # Add the host mass constraint and project out the existing fit.
    Z = solve_triangular(W, np.c_[A[~h], test[~h]], lower=True)
    prior = np.zeros(Z.shape[1])
    prior[14] = 1 / 0.07
    Z = np.vstack((Z, prior))
    B, F = Z[:, :28], Z[:, 28:]
    scale = np.linalg.norm(B, axis=0)
    x, _, rank, _ = np.linalg.lstsq(B / scale, F, rcond=None)
    assert rank == 28
    u = x / scale[:, None]
    left = F - B @ u
    S = rows[h, 11:]
    V = S.T / (rows[h, 3] ** 2 + 1.2 ** 2)
    response = np.linalg.solve(V @ S, V)[:2] @ (test[h] - A[h] @ u)
    # The required uniform Gaia drift is degenerate with the proper-motion fit.
    drift = np.linalg.solve(response[:, -2:], target)
    # Allow independent nonnegative contributions to the optical centre of light.
    # Scale is determined by the required angular displacement alone.
    R = response[:, -4:-2]
    flux, miss = nnls(R, target)
    equal = R.sum(1)
    f = max(0.0, target @ equal / (equal @ equal))
    # Solve exactly for a face-on sine/cosine that would supply the held-out shift.
    # For each period and sense, track the effect remaining in the other data.
    pairs = response[:, :-4].T.reshape(-1, 2, 2).transpose(0, 2, 1)
    phase = np.linalg.solve(pairs, np.broadcast_to(target, (len(pairs), 2))[..., None])[..., 0]
    impact = np.einsum("nij,ij->ni", left[:, :-4].reshape(len(left), -1, 2), phase)
    amp = np.linalg.norm(phase, axis=1)
    signal = np.linalg.norm(impact, axis=0)
    m = d["star"][0] + d["m_b"][0] / MJ
    unit = np.cbrt(GM * (np.tile(PERIODS, 2) / (2 * np.pi)) ** 2)
    mass = amp / d["parallax"][0] / unit * m ** (2 / 3)
    for _ in range(12):
        mass = amp / d["parallax"][0] / unit * (m + mass) ** (2 / 3)
    return dict(
        drift=drift,
        light=flux,
        miss=miss,
        light_equal=f,
        miss_equal=np.linalg.norm(target - f * equal),
        costs=np.linalg.norm(left[:, -4:-2] @ flux),
        amp=amp,
        dist=signal,
        mass=mass * MJ,
    )


def main():
    rows, m, _ = arrays()
    d = load("nohip")
    sample = take(d, subset(d, 96, 549))
    target = np.array(
        json.loads((OUT / "astrometry.json").read_text())["scan_tests"]["all"]["mean"][:2]
    )
    raw = [single(rows, m, take(sample, i), target) for i in range(len(sample["star"]))]

    def q(key):
        return np.percentile([v[key] for v in raw], [16, 50, 84], axis=0).tolist()

    result = dict(
        n=len(raw),
        target_mas=target.tolist(),
        quantiles=[0.16, 0.5, 0.84],
        drift_masyr=q("drift"),
        optical_fractions_G_H=q("light"),
        optical_unmatched_mas=q("miss"),
        optical_signal_distance=q("costs"),
        optical_common=q("light_equal"),
        optical_common_unmatched_mas=q("miss_equal"),
        period_years=np.tile(PERIODS, 2).tolist(),
        sense=[1] * len(PERIODS) + [-1] * len(PERIODS),
        angular_radius_mas=q("amp"),
        signal_distance=q("dist"),
        mass_MJ=q("mass"),
    )
    (OUT / "physical_checks.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(
        "Gaia drift",
        q("drift")[1],
        "light",
        q("light")[1],
        q("miss")[1],
        "distance",
        q("costs")[1],
    )
    print("circular", np.round(q("dist")[1], 2), np.round(q("mass")[1], 2))


if __name__ == "__main__":
    main()
