"""Estimate the size of neglected perturbations on the actual observing baseline."""
from concurrent.futures import ThreadPoolExecutor
import json
import numpy as np
from secular import OUT, GM, JD, SPEED, take, load, subset
from orbits import simulate, add_pn, barycentric
from gravity import arrays


def trajectory(d, jd, epoch=JD, relativity=True):
    # Use two integrations from the same osculating state, one in each time direction.
    states = np.empty((len(jd), 3, 6))
    for side in [np.flatnonzero(jd < epoch)[::-1], np.flatnonzero(jd >= epoch)]:
        if not len(side):
            continue
        sim = simulate(d, epoch)
        if relativity:
            add_pn(sim)
        for i in side:
            if jd[i] != epoch:
                sim.integrate((jd[i] - epoch) / 365.25)
            sim.serialize_particle_data(xyzvxvyvz=states[i])
    if not np.isfinite(states).all():
        raise ArithmeticError("direct integration is not finite")
    return states


def rms(x):
    return np.sqrt(np.mean(x ** 2))


def test_draw(d, rows, epoch):
    jd, back = np.unique(rows[:, 0], return_inverse=True)
    jd = jd.ravel()
    direct = trajectory(d, jd, epoch)
    analytic = barycentric(d, jd)[0]
    delta = (direct - analytic)[back]
    # Positive delta means larger predicted coordinate for the direct representation.
    rv, g, h, img = [rows[:, 1] == k for k in range(4)]
    dv = delta[rv, 0, 5] * SPEED
    rel = (delta[img, 2, :2] - delta[img, 0, :2]) * d["parallax"][0]
    pos = delta[:, 0, [1, 0]] * d["parallax"][0]
    al = np.sum(rows[:, 5:7] * pos, axis=1)
    # Estimate the effect on the held-out prediction after refitting the six
    # astrometric nuisance terms in Gaia. Keep physical states fixed.
    X = rows[:, 5:11].copy()
    X[:, 4] += np.sum(rows[:, 5:7] * direct[back, 0][:, [1, 0]], axis=1)
    G = rows[g]
    cov = np.diag(G[:, 3] ** 2) + (G[:, None, 4] == G[None, :, 4]) * (d["J_Gaia"][0] * 0.001) ** 2
    gram = np.linalg.solve(cov, X[g]).T
    delta_beta = -np.linalg.solve(gram @ X[g], gram @ al[g])
    after = al + X @ delta_beta
    H = rows[h, 11:]
    K = H.T / (rows[h, 3] ** 2 + 1.2 ** 2)
    change = np.linalg.solve(K @ H, K @ after[h])[:2]
    return [
        rms(dv),
        max(abs(dv)),
        max(abs(al[g])),
        max(abs(al[h])),
        max(np.linalg.norm(rel, axis=1)),
        rms(after[g]),
        *change,
        np.linalg.norm(change),
    ]


def main(count=240):
    rows, meta, _ = arrays()
    names = [
        "rv_rms_mps",
        "rv_max_mps",
        "gaia_max_al_mas",
        "hip_max_al_mas",
        "image_max_mas",
        "gaia_refit_rms_mas",
        "hip_prediction_delta_E_mas",
        "hip_prediction_delta_N_mas",
        "hip_prediction_shift_mas",
    ]
    results = dict(
        n_per_case=count,
        quantiles=[0.025, 0.5, 0.975, 1.0],
        years=(
            (rows[:, 0].min() - 2451545.0) / 365.25 + 2000,
            (rows[:, 0].max() - 2451545.0) / 365.25 + 2000,
        ),
    )
    # Different plausible osculation times guard against an arbitrary epoch choice.
    for case in ("nohip", "global"):
        full = load(case)
        part = take(full, subset(full, count, 787))
        for epoch in (JD, 2451545 + 17.5 * 365.25):

            def worker(i):
                return test_draw(take(part, i), rows, epoch)

            with ThreadPoolExecutor(max_workers=2) as pool:
                results1 = np.array(list(pool.map(worker, range(count))))
            key = f"{case}_{epoch}"
            block = {
                k: np.quantile(v, results["quantiles"]).tolist() for k, v in zip(names, results1.T)
            }
            results[key] = block
            print(
                key,
                "Hipparcos delta",
                block["hip_prediction_shift_mas"],
                "RV rms",
                block["rv_rms_mps"],
                flush=True,
            )
    # Conservative maximization of the projected acceleration of wide B
    # at its approximate projected radius, all acceleration in sky plane.
    results["wide_B"] = dict(
        mass_sun=0.55,
        separation_au=2000,
        displacement_mas=0.5 * GM * 0.55 / (2000 ** 2) * 26.25 ** 2 * 23.84,
    )
    (OUT / "baseline.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
