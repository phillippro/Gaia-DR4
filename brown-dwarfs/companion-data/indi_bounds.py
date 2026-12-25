"""Conditional upper bounds on a dark satellite in each epsilon Indi subsystem.

Use the same three Gaia series and sky projections as the blind search. Compare
information from successive sets of images, alternative calibration assumptions
and allowing a second arbitrary circular perturbation on the other brown dwarf
at the exact same period. Bound the projected circular radius over all phase and
orientation, then check the local approximation by reoptimizing the wide orbit.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from indi import data
from indi_model import Model, physical
from indi_primary import ACAT, Triple, geometry
from indi_timing import standard, timings
from inventory import read, save
from orbit_bounds import orientations, support
from satellite import HOSTS, jacobian, reflex, stability, template

PERIODS = [
    10.0,
    12.890390147719557,
    15.0,
    20.0,
    20.00150466445982,
    25.0,
    30.0,
    40.0,
    50.0,
    60.0,
    75.0,
    90.0,
    100.0,
    120.0,
    150.0,
    180.0,
]


class Plates(Triple):
    """Allow a fresh radial scale and rotation offset in each annual NACO season."""

    def __init__(self, a, g, n, depth):
        super().__init__(a, g, n, depth)
        N = len(n)
        C = np.diag(self.sigma[self.ng :] ** 2)
        year = np.floor(n.year.values)
        valid = n.instrument.values == "NACO"
        for k in np.unique(year[valid]):
            r = (valid & (year == k)) * n.rho.values * 1.0e3
            C[:N, :N] += np.outer(r, r) * 0.001 ** 2
            C[N:, N:] += np.outer(r, r) * np.deg2rad(0.05) ** 2
        self.plate = np.linalg.inv(np.linalg.cholesky(C))
        assert np.allclose(self.plate @ C @ self.plate.T, np.eye(2 * N))

    def whiten(self, x):
        out = super().whiten(x)
        out[self.ng :] = self.plate @ x[self.ng :]
        return out


def cases():
    epochs = pd.read_csv("results/indi_epochs.csv")
    a = standard()
    depth = float(ACAT["parallax"]) * geometry()
    g, n = data(epochs)
    noimages = n.iloc[:0].copy()
    old = data(epochs, only=[])[1]
    nominal = Triple(a, g, n, depth)
    yield "three sources", nominal, False
    yield "two sources", Model(g, n), False
    yield "without HST or JWST", Triple(a, g, old, depth), False
    yield "Gaia only", Triple(a, g, noimages, depth), False
    yield "shared scans", Triple(a, g, n, depth, common_A=0.5), False
    yield "two signals", nominal, True
    timing = read("results/indi_naco_log.csv")
    ga, nea = timings(timing)
    yield "ESO timing", Triple(a, ga, nea, depth), False
    yield "seasonal plates", Plates(a, ga, nea, depth), False
    drop = [float(r["mid_year"]) for r in timing if r["n_short"] == "True"]
    screened = nea[~nea.year.isin(drop)]
    assert len(screened) == 35
    yield "remove short logs", Triple(a, ga, screened, depth), False
    yield "double imaging errors", Triple(
        a, g, n.assign(srho=2.0 * n.srho, spa=2.0 * n.spa), depth
    ), False


def project(X, Q):
    return X - Q @ (Q.T @ X)


def calculate():
    rows = []
    size = 96
    directions = orientations(size)
    factor = 1.0 / np.cos(0.5 * np.pi / size) ** 2
    ref = None
    start = np.array([11.0, 0.54, 2010.16, 0.79])
    for name, model, both in cases():
        fit = model.fit(start=start)
        base = physical(fit.p)
        if ref is None:
            ref = base
            start = fit.p[:4]
        print(name, len(model.n), base["period"], base["mass_Ba"], base["mass_Bb"], flush=True)
        H = jacobian(model, fit.p)
        assert np.linalg.matrix_rank(H) == H.shape[1]
        Q = np.linalg.qr(H)[0]
        bases = [template(model, h, PERIODS) for h in HOSTS]
        for h, host in enumerate(HOSTS):
            for j, p in enumerate(PERIODS):
                full = bases[h][j]
                nuisance = None
                u = Q
                if both:
                    nuisance = bases[1 - h][j]
                    total = np.column_stack([H, model.whiten(nuisance)])
                    assert np.linalg.matrix_rank(total) == total.shape[1]
                    u = np.linalg.qr(total)[0]
                X = project(model.whiten(full), u)
                y = project(fit.white, u)
                b, extreme, lo, hi = support(X, y, directions, factor)
                # Fix the conversion to the full three-source binary fit in all comparisons.
                # The wide orbit measures a combined subsystem mass, unlike an isolated B mass.
                mass = ref["mass_" + host]
                axis = reflex(p, 1.0, mass, ref["parallax"])
                best = np.linalg.norm(b.reshape(2, 2), 2)
                sigma = np.sqrt(np.linalg.eigvalsh(np.linalg.inv(X.T @ X)))
                gain = np.sum((X @ b) ** 2)
                alt = np.column_stack([full, nuisance]) if both else full
                profile = model.fit(start=fit.p[:4], extra=alt)
                edge = model.fit(start=profile.p[:4], data=model.y - full @ extreme, extra=nuisance)
                delta = edge.white @ edge.white - profile.white @ profile.white
                assert np.isclose(np.sum((X @ (extreme - b)) ** 2), chi2.ppf(0.99, 4))
                rows.append(
                    dict(
                        model=name,
                        host=host,
                        day=p,
                        n_images=len(model.n),
                        n_gaia=len(model.g) - int("depth" in set(model.g.host)),
                        q_wide=base["q"],
                        wide_period_yr=base["period"],
                        mass_basis_mj=mass,
                        parallax_basis_mas=ref["parallax"],
                        test_particle_days=stability(ref, host)["period_d"],
                        mas_per_mj=axis,
                        axis_fit=best,
                        axis_lo=lo,
                        axis_99=hi,
                        grid_error=hi - lo,
                        mass_99_mj=hi / axis,
                        fit_mass_mj=best / axis,
                        gain=gain,
                        edge_delta=delta,
                        best_sigma_mas=sigma[0],
                        worst_sigma_mas=sigma[-1],
                        rcond=sigma[0] / sigma[-1],
                        rank=np.linalg.matrix_rank(X),
                        angular_grid=size,
                    )
                )
    save("results/indi_bounds.csv", rows)
    df = pd.DataFrame(rows)
    print(
        df[df.day.isin([20.0, 30.0, 60.0, 100.0, 180.0])]
        .pivot(index=["model", "host"], columns="day", values="mass_99_mj")
        .round(3)
    )
    print(df.groupby("model").edge_delta.agg(["min", "max"]))


if __name__ == "__main__":
    calculate()
