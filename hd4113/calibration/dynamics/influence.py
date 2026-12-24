"""Influence of Gaia transit blocks and the choice of SPHERE reduction."""
import json
import numpy as np
from scipy.special import logsumexp
from secular import BASE, OUT, JD, take, subset, load
from orbits import barycentric
from astrometry import DIR
from model import Model
from report import solve_transposed
from gravity import arrays
from response import encode
from imaging import IMAGES


def design(rows, h, part):
    # The first six linear coefficients include position, proper motion,
    # parallax and colour. Project each model onto all five Hipparcos terms.
    X = h[:, 11:]
    L = X.T / (h[:, 3] ** 2 + 1.2 ** 2)
    w = DIR @ np.linalg.solve(L @ X, L)[:2]
    base = w @ h[:, 2]
    z = np.tile(w @ h[:, 5:11], (len(part["P_b"]), 1))
    for i in range(0, len(z), 256):
        sub = {k: v[i : i + 256] for k, v in part.items()}
        pos = barycentric(sub, h[:, 0])[:, :, 0, :2][:, :, ::-1]
        z[i : i + 256, 4] += np.sum(pos * h[:, 5:7], axis=2) @ w
    return base, z


def changes(rows, transits):
    g = rows[:, 1] == 1
    for i in np.unique(rows[g, 4]):
        yield "group_" + str(int(i)), rows[~(g & (rows[:, 4] == i))], True
    special = np.zeros_like(g)
    special[g] = transits.gates != "4"
    yield "drop_mixed_gates", rows[~special], True
    yield "independent", rows, False
    for name, j, r, s, a, sd in IMAGES[2:]:
        copy = rows.copy()
        i = np.flatnonzero((rows[:, 1] == 3) & (rows[:, 4] == 0))[2 * j]
        ang = np.deg2rad(a)
        copy[i : i + 2, 2:4] = [[r, s], [0, r * np.deg2rad(sd)]]
        copy[i : i + 2, 5:7] = [[np.sin(ang), np.cos(ang)], [np.cos(ang), -np.sin(ang)]]
        yield name, copy, True
    for t in (0, 1):
        mask = np.zeros(len(rows), bool)
        mask[np.flatnonzero((rows[:, 1] == 3) & (rows[:, 4] == 0))[2 * t : 2 * t + 2]] = True
        yield f"omit_SP_{2015+t}", rows[~mask], True


def main():
    rows, m, scans = arrays()
    full = load("nohip")
    idx = subset(full, 8400, 240)
    d = take(full, idx)
    nominal, p = design(rows, rows[rows[:, 1] == 2], d)
    raw = []
    for j in range(4):
        with np.load(BASE / "nohip" / f"production{j}.npz") as z:
            raw.append(z["p"][2000::20])
    param = np.concatenate(raw, axis=1).transpose(1, 0, 2).reshape(-1, 24)[idx]
    np.testing.assert_allclose(param[:, :15], encode(d), atol=1.0e-8)

    def evaluate(a, shared):
        model = Model((a, m, scans), shared=shared, hip=False, state_jd=JD)
        score, mom = model(param, True)
        mean = solve_transposed(mom[:, 35:156].reshape(-1, 11, 11), mom[:, 24:35])
        return score, nominal - (p * mean[:, :6]).sum(1)

    log0, u0 = evaluate(rows, True)
    results = dict(reference=float(u0.mean()), n=len(idx), sensitivity={})
    for key, a, shared in changes(rows, scans):
        log, u = evaluate(a, shared)
        wt = np.exp(log - log0 - logsumexp(log - log0))
        stats = dict(
            weight_ess=float(1 / (wt @ wt)),
            max_weight=float(wt.max()),
            mean_cross=float(u @ wt),
            mean_iC=float(d["i_C"] @ wt),
        )
        results["sensitivity"][key] = stats
    groups = [v for k, v in results["sensitivity"].items() if k.startswith("group_")]
    results["leave_group"] = dict(
        n=len(groups),
        min_ess=min(v["weight_ess"] for v in groups),
        cross_range=[min(v["mean_cross"] for v in groups), max(v["mean_cross"] for v in groups)],
    )
    print(results["reference"], results["leave_group"])
    print({k: v for k, v in results["sensitivity"].items() if not k.startswith("group_")})
    (OUT / "influence.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
