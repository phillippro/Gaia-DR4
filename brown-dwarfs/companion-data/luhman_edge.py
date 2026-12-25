"""Resolve the 214.48 day, 0.179275 Jupiter mass comparison on Luhman 16 AB.

Check the actual fixed mass with all orientations. Compare its best fit
and its uniformly averaged likelihood with the binary solution. This test
uses the Bedin labels, an assigned component, and an exactly circular orbit.
"""
import numpy as np
from numba import njit
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp

from inventory import read, save
from orbit3d import H, bound, linear_form, orientation, reject
from orbits import KM, MJ, TAU, YR

M0 = 0.179275
P0 = 214.48
COST_PRECISION = 2.0e-6


@njit
def smallest(Q, b, a, tol, initial):
    """Bound min (a*w-b)'Q(a*w-b) on rotations with supporting planes.

    At c=a*w0, f(x) >= f(c) + 2 u'(x-c) where u=Q(c-b).
    Prune if even this lower bound exceeds the incumbent minus tolerance.
    """
    best = (initial - b) @ Q @ (initial - b)
    win = initial.copy()
    u = np.empty(6)
    v = np.empty(6)
    w = np.empty(6)
    T = np.empty((4, 4))
    q = np.empty(4)
    stack = np.zeros((432, 5))
    boxes = 0
    for fixed in range(4):
        stack[0, :] = 0.0
        stack[0, fixed] = 1.0
        n = 1
        while n > 0:
            n -= 1
            boxes += 1
            for j in range(4):
                q[j] = stack[n, j]
            level = int(stack[n, 4])
            if boxes >= 3000000 or level >= 56:
                raise ArithmeticError("Unresolved orientation box")
            width = 0.5 ** level
            orientation(q, w)
            for j in range(6):
                v[j] = a * w[j] - b[j]
            cost = 0.0
            support = 0.0
            for j in range(6):
                u[j] = 0.0
                for k in range(6):
                    u[j] += Q[j, k] * v[k]
                cost += v[j] * u[j]
                support += a * w[j] * u[j]
            if cost < best:
                best = cost
                for j in range(6):
                    win[j] = a * w[j]
            support += 0.5 * (best - tol - cost)
            linear_form(u, T)
            if reject(q, fixed, width, T, a, a, support):
                continue
            for i in range(8):
                bit = 1
                for j in range(4):
                    if j == fixed:
                        stack[n, j] = 1.0
                    else:
                        stack[n, j] = q[j] + (0.5 * width if i & bit else -0.5 * width)
                        bit *= 2
                stack[n, 4] = level + 1
                n += 1
    return best, win, boxes


def directions(step):
    """Isotropic normal with an independent, uniform orbital phase."""
    x, m = np.polynomial.legendre.leggauss(step)
    count = step * 2
    a = TAU * (np.arange(count) + 0.5) / count
    ci, O, t = np.meshgrid(x, a, a, indexing="ij")
    ci, O, t = ci.ravel(), O.ravel(), t.ravel()
    si = np.sqrt(1.0 - ci * ci)
    co, so = np.cos(O), np.sin(O)
    ct, st = np.cos(t), np.sin(t)
    w = np.stack(
        [
            co * ct - so * ci * st,
            -co * st - so * ci * ct,
            so * ct + co * ci * st,
            -so * st + co * ci * ct,
            si * st,
            si * ct,
        ],
        axis=1,
    )
    r = w.reshape(-1, 3, 2)
    assert np.max(abs(r.transpose(0, 2, 1) @ r - np.eye(2))) < 1.0e-11
    weights = np.repeat(0.5 * m / count ** 2, count ** 2)
    np.testing.assert_allclose(weights.sum(), 1.0)
    return w, weights


def average(Q, b, a, directions):
    W, weights = directions

    def likelihood(k):
        d = a * W[:, k]
        A = Q[k, k]
        return d @ (A @ b[k]) - 0.5 * np.sum((d @ A) * d, axis=1)

    sky = likelihood(slice(0, 4))
    rv = likelihood(slice(4, 6))
    return np.array([np.exp(logsumexp(z, b=weights)) for z in (sky, rv, sky + rv)])


def warm_start(Q, b, a, grid):
    # Only start the branch search from a feasible value. Optimality does
    # not depend on this local refinement finding a global optimum.
    W = grid[0]
    v = a * W - b
    j = np.argmin(np.sum((v @ Q) * v, axis=1))
    w = W[j].reshape(3, 2)

    def at(x):
        return a * (Rotation.from_rotvec(x).as_matrix() @ w).ravel()

    def objective(x):
        trial = at(x) - b
        return trial @ Q @ trial

    return at(minimize(objective, np.zeros(3), method="BFGS").x)


def main():
    tests = [
        r
        for r in read("results/joint_limits.csv")
        if r["selection"] == "specified" and float(r["period"]) == P0
    ]
    cert = {r["id"]: r for r in read("results/joint_certificates.csv")}
    output = []
    fine = directions(32)
    coarse = directions(16)
    assert len(tests) == 14
    for r in tests:
        c = cert[r["id"]]
        b = np.array([float(c["c%d" % i]) for i in range(6)])
        Q = np.zeros((6, 6))
        for i in range(6):
            for j in range(i, 6):
                Q[i, j] = Q[j, i] = float(c["q%d%d" % (i, j)])
        mass = float(r["host_mj"])
        per_mj = float(r["plx"]) * (P0 / YR) ** (2.0 / 3.0) * (mass / MJ) ** (1.0 / 3.0) / mass
        a = per_mj * M0
        ref = np.array([float(c["w%d" % i]) for i in range(6)]) / float(c["witness"])
        left = ref.reshape(3, 2)

        def rotate(v):
            return (Rotation.from_rotvec(v).as_matrix() @ left).ravel()

        def negative_radius(v):
            z = rotate(v)
            k = z @ Q @ z
            t = z @ Q @ b
            return -(t + np.sqrt(max(0.0, t * t - k * (b @ Q @ b - H)))) / k

        ray = rotate(minimize(negative_radius, np.zeros(3), method="BFGS", tol=1.0e-10).x)
        edge = bound(Q, b, float(r["sky_six_mas"]), tol=1.0e-7, warm=ray)
        start = warm_start(Q, b, a, coarse)
        cost, x, n = smallest(Q, b, a, COST_PRECISION, start)
        null = b @ Q @ b
        assert cost < H or cost - COST_PRECISION > H
        assert (cost < H) == (edge["witness"] / per_mj >= M0)
        assert (cost < H) == (edge["upper"] / per_mj >= M0)
        assert abs((x - b) @ Q @ (x - b) - cost) < 1.0e-7
        rates = average(Q, b, a, fine)
        short = average(Q, b, a, coarse)
        residual = x - b
        sky = residual[:4] @ Q[:4, :4] @ residual[:4]
        rv = residual[4:] @ Q[4:, 4:] @ residual[4:]
        np.testing.assert_allclose(sky + rv, cost)
        record = dict(
            id=r["id"],
            source_id=r["source_id"],
            target=r["target"],
            setup=r["setup"],
            mass=M0,
            period=P0,
            mas=a,
            semimajor_mas_per_mj=per_mj,
            lower_mj=edge["witness"] / per_mj,
            upper_mj=edge["upper"] / per_mj,
            cost_min_lower=cost - COST_PRECISION,
            cost_min_upper=cost,
            threshold=H,
            inside=cost < H,
            null_cost=null,
            delta_best=cost - null,
            delta_best_sky=sky - b[:4] @ Q[:4, :4] @ b[:4],
            delta_best_rv=rv - b[4:] @ Q[4:, 4:] @ b[4:],
            K_max=TAU * KM * a / P0 / float(r["plx"]),
            K_at_best=TAU * KM * np.linalg.norm(x[4:]) / P0 / float(r["plx"]),
            boxes=n,
            orientations=len(fine[1]),
            sky_ratio=rates[0],
            rv_ratio=rates[1],
            joint_ratio=rates[2],
            rv_given_sky=rates[2] / rates[0],
            coarse_joint_ratio=short[2],
            max_rel_change=np.max(abs(short / rates - 1.0)),
        )
        record.update({"best%d" % i: z for i, z in enumerate(x)})
        print(
            record["target"],
            record["setup"],
            np.round(
                [
                    record["upper_mj"],
                    cost - H,
                    record["delta_best"],
                    rates[2],
                    record["max_rel_change"],
                ],
                8,
            ),
            flush=True,
        )
        output.append(record)
    save("results/luhman_edge.csv", output)


if __name__ == "__main__":
    main()
