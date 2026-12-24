"""Enlarge the region explored by the common-orbit diagnostic.

At fixed total mass the wide semimajor axis may reach 600 au as before.
Parameterize the transverse speed as a fraction of the allowed speed to
permit larger line-of-sight distances without unphysical square roots.
These are profile fits with fixed weights, not marginal likelihoods.
"""
import numpy as np
from scipy.optimize import least_squares
from observations import b, OUT, read
from coupled import Coupled, PERIODS, starts


def speed(x, m):
    r = np.linalg.norm([x[0] / m.plx, x[1] / m.plx, x[2]])
    return b.TAU * np.sqrt(m.total * (2 / r - 1 / 600.0)) * m.plx


def encode(x, m):
    a = x.copy()
    a[3] = np.hypot(*x[3:5]) / speed(x, m)
    a[4] = np.arctan2(x[3], x[4])
    return a


def decode(a, m):
    x = a.copy()
    x[3:5] = a[3] * speed(a, m) * np.array([np.sin(a[4]), np.cos(a[4])])
    return x


def extended(m, x, zlim, emax, kmax):
    low = np.array(
        [
            90.0,
            -275.0,
            -zlim,
            0.001,
            -np.pi,
            -1.0,
            500.0,
            0.001,
            -30.0,
            -30.0,
            5.0,
            -0.985,
            -30.0,
            1.327,
            0.001,
            -30.0,
            -30.0,
            1000.0,
        ]
    )
    high = np.array(
        [
            125.0,
            -235.0,
            zlim,
            1 - 1e-9,
            np.pi,
            1.0,
            1600.0,
            emax,
            30.0,
            30.0,
            kmax,
            0.985,
            30.0,
            1.330,
            0.45,
            30.0,
            30.0,
            10000.0,
        ]
    )
    initial = encode(x, m)
    use = np.arange(len(x)) != 6

    def model(y):
        a = initial.copy()
        a[use] = y
        return decode(a, m)

    result = least_squares(
        lambda y: m.residual(model(y)),
        np.clip(initial, low, high)[use],
        bounds=(low[use], high[use]),
        x_scale="jac",
        max_nfev=300,
        ftol=1e-9,
        xtol=1e-10,
    )
    return model(result.x), result


def run():
    m = Coupled()
    trials = read("coupled_all.tsv")
    rows = []
    best = []
    for tag, zlim, emax, kmax in [
        ("distance", 300.0, 0.95, 500.0),
        ("moderate_e", 300.0, 0.8, 500.0),
        ("extended", 300.0, 0.98, 800.0),
    ]:
        for period in PERIODS:
            base = [
                r
                for r in trials
                if r["case"] == "standard"
                and r["success"] == "True"
                and float(r["P_A_d"]) == period
            ]
            if len(base) < 2:
                raise ValueError("finish the standard fits first")
            seeds = []
            for subset in [
                base,
                [r for r in base if float(r["z_au"]) > 0],
                [r for r in base if float(r["z_au"]) < 0],
                [r for r in base if float(r["e_A"]) < 0.90],
            ]:
                if not subset:
                    continue
                r = min(subset, key=lambda v: float(v["score"]))
                if r not in seeds:
                    seeds.append(r)
            init = [b.unpack(r) for r in seeds]
            if tag == "distance":
                for x, z in zip(starts(period), (-190.0, 190.0, -18.0, 18.0, -245.0, 245.0)):
                    x[2] = z
                    init.append(x)
            else:
                prev = next(r for r in best if r["case"] == "distance" and r["P_A_d"] == period)
                x = b.unpack(prev)
                init.append(x)
                for z in (-180.0, 180.0):
                    y = x.copy()
                    y[2] = z
                    init.append(y)
            runs = []
            for j, x0 in enumerate(init):
                x, r = extended(m, x0, zlim, emax, kmax)
                row = m.record(x, r, tag, j)
                row.update(z_limit=zlim, e_limit=emax, K_limit=kmax)
                row["near_limit"] = bool(
                    abs(x[2]) >= zlim - 0.01
                    or row["a_AB_au"] > 599.95
                    or abs(x[11]) > 0.98495
                    or x[7] > emax - 0.00005
                    or x[10] > kmax - 0.01
                )
                rows.append(row)
                if r.success:
                    runs.append(row)
                print(
                    tag,
                    period,
                    j,
                    r.success,
                    round(row["score"], 4),
                    round(x[2], 1),
                    round(x[7], 3),
                    round(row["a_AB_au"], 1),
                    flush=True,
                )
                b.write_table(OUT / "boundary_all.tsv", rows)
            if not runs:
                raise ValueError("no converged solution")
            best.append(min(runs, key=lambda v: v["score"]))
            b.write_table(OUT / "boundary.tsv", best)


if __name__ == "__main__":
    run()
