"""First-order response to three-body perturbations with Hipparcos withheld.

Compare the two ways to predict the same measurements at matched states.
Linearize the Keplerian predictions, not the noise or the observed residuals.
This quantifies how much of the N-body signal can be absorbed by refitting.
"""
from concurrent.futures import ThreadPoolExecutor
import json
import numpy as np
from scipy.linalg import solve_triangular
from secular import OUT, JD, SPEED, take, subset, load
from orbits import barycentric
from baseline import trajectory, rms
from gravity import arrays
from diagnostics import elements


def encode(d):
    return np.column_stack(
        (
            d["P_b"],
            d["Tp_b"] - 2451145,
            d["e_b"],
            np.deg2rad(d["omega_b"]),
            d["K_b"],
            np.cos(np.deg2rad(d["i_b"])),
            np.deg2rad(d["node_b"]),
            *(
                d[k]
                for k in ("rho_AU", "PA", "depth_AU", "v_sky_r", "v_sky_t", "v_z", "m_C", "star")
            ),
        )
    )


def observable(states, plx, rows):
    rv, im = rows[:, 1] == 0, rows[:, 1] == 3
    projected = states[:, :, 0, :][:, :, [1, 0]].copy()
    projected[:, im] = states[:, im, 2, :][:, :, [1, 0]] - projected[:, im]
    y = plx[:, None] * np.sum(projected * rows[:, 5:7], axis=2)
    y[:, rv] = states[:, rv, 0, 5] * SPEED
    return y


def matrix(d, rows, nrv):
    rv, g, h, img = [rows[:, 1] == j for j in range(4)]
    trial = encode(d)[0]
    dates = rows[:, 0]
    ref = barycentric(d, dates)
    original = observable(ref, d["parallax"], rows)[0]
    # Derivatives at the fitted two-body orbit. All 15 physical parameters,
    # all six Gaia coefficients and seven independent RV constants are free.
    steps = np.array(
        [1e-5, 1e-4, 1e-6, 1e-6, 1e-4, 1e-6, 1e-6, 1e-5, 1e-7, 1e-5, 1e-6, 1e-6, 1e-6, 1e-4, 1e-6]
    )
    pert = trial + np.r_[np.diag(steps), -np.diag(steps)]
    orbit = elements(np.pad(pert, ((0, 0), (0, 9))), JD)
    f = observable(barycentric(orbit, dates), np.full(30, d["parallax"][0]), rows)
    A = np.zeros((len(rows), 28))
    A[:, :15] = (f[:15] - f[15:]).T / (2 * steps)
    A[:, 15:21] = rows[:, 5:11]
    A[img, 15:21] = 0
    A[~rv, 19] += original[~rv] / d["parallax"][0]
    A[rv, 21:] = np.eye(7)[rows[rv, 4].astype(int)]
    assert len(nrv) == 7
    C = np.diag(rows[:, 3] ** 2)
    for j, k in enumerate(("C98", "C07", "MIKE", "Keck1", "Keck2", "PFS1", "PFS2")):
        mask = rv & (rows[:, 4] == j)
        C[mask, mask] += d["J_" + k][0] ** 2
    groups = rows[g, 4]
    C[np.ix_(g, g)] += (groups[:, None] == groups[None, :]) * (d["J_Gaia"][0] * 0.001) ** 2
    W = np.linalg.cholesky(C[np.ix_(~h, ~h)])
    return A, W


def check(d, rows, nrv, exact=False):
    rv, h = rows[:, 1] == 0, rows[:, 1] == 2
    trial = encode(d)[0]
    jd, inv = np.unique(rows[:, 0], return_inverse=True)
    dates = rows[:, 0]
    ref = barycentric(d, dates)
    direct = trajectory(d, jd)[inv]
    original = observable(ref, d["parallax"], rows)[0]
    shift = observable(direct[None], d["parallax"], rows)[0] - original
    A, W = matrix(d, rows, nrv)
    rhs = solve_triangular(W, np.c_[A[~h], -shift[~h]], lower=True)
    S = np.zeros(29)
    S[14] = 1 / 0.07
    rhs = np.vstack((rhs, S))
    scale = np.linalg.norm(rhs[:, :-1], axis=0)
    x, _, rank, _ = np.linalg.lstsq(rhs[:, :-1] / scale, rhs[:, -1], rcond=None)
    assert rank == 28
    delta = x / scale
    change = shift + A @ delta
    # Optionally repeat the direct integration at the displaced state.
    if exact:
        new = elements(np.pad((trial + delta[:15])[None], ((0, 0), (0, 9))), JD)
        val = observable(trajectory(new, jd)[inv][None], d["parallax"] + delta[19], rows)[0]
        change = val - original + A[:, 15:] @ delta[15:]
        change[~rv] -= original[~rv] * delta[19] / d["parallax"][0]
    H = rows[h, 11:]
    K = H.T / (rows[h, 3] ** 2 + 1.2 ** 2)
    projected = np.linalg.solve(K @ H, K @ change[h])[:2]
    left = solve_triangular(W, change[~h], lower=True)
    return dict(
        initial_rms_mps=rms(shift[rv]),
        refit_rms_mps=rms(change[rv]),
        hip_E_mas=projected[0],
        hip_N_mas=projected[1],
        hip_mas=np.linalg.norm(projected),
        delta_P_b_d=delta[0],
        delta_e_b=delta[2],
        delta_mass_C=delta[13],
        refit_squared_distance=left @ left,
    )


def main(n=240):
    rows, m, _ = arrays()
    d = load("nohip")
    part = take(d, subset(d, n, 787))

    def work(i):
        return check(take(part, i), rows, m["n_rv"], exact=True)

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows1 = list(pool.map(work, range(n)))
    levels = [0.025, 0.16, 0.5, 0.84, 0.975, 1.0]
    out = dict(
        case="nohip",
        n=n,
        epoch=JD,
        quantiles=levels,
        exact_reevaluation=True,
        effects={k: np.quantile([r[k] for r in rows1], levels).tolist() for k in rows1[0]},
    )
    (OUT / "response.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(out["effects"])


if __name__ == "__main__":
    main()
