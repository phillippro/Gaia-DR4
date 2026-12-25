"""Stress tests and injection-recovery on the final A/Ba/Bb and image data.

Keep the two-source historical power test intact. Carry its definition of
recovery to the new observing windows and the projected optical measurements.
"""
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from fors_orbit import Projected
from indi_bounds import project
from indi_envelope import detailed
from indi_follow import TAG, visits
from indi_model import physical
from indi_power import injections
from inventory import read, save
from orbit_bounds import orientations, support
from satellite import HOSTS, YEAR, Scan, jacobian, reflex, stability, template


class Correlated(Projected):
    """One scale and rotation error per NACO season plus a radial zero point."""

    def __init__(self, added, optical):
        self.transform = None
        super().__init__(added, optical)
        n = len(self.n)
        extra = (self.n.instrument == TAG).to_numpy()
        mask = (self.n.instrument == "NACO").to_numpy() | extra
        assert extra.sum() == 5 and mask.sum() == 37
        years = np.floor(self.n.year.to_numpy())
        zero = np.zeros(n)
        # The same radial error across the new reductions only.
        terms = [np.r_[1.5 * extra, zero]]
        for yr in np.unique(years[mask]):
            radius = self.n.rho.to_numpy() * 1000.0 * mask * (years == yr)
            terms.extend([np.r_[0.001 * radius, zero], np.r_[zero, np.deg2rad(0.05) * radius]])
        g = np.column_stack(terms) / self.sigma[self.ng :, None]
        assert not np.any(g[self.empty - self.ng])
        C = np.eye(2 * n) + g @ g.T
        self.transform = np.linalg.inv(np.linalg.cholesky(C))
        np.testing.assert_allclose(
            self.transform @ C @ self.transform.T, np.eye(2 * n), atol=1.0e-10
        )

    def whiten(self, x):
        w = super().whiten(x)
        if self.transform is not None:
            w[self.ng :] = self.transform @ w[self.ng :]
        return w


def both_limits(model, periods):
    """Condition on arbitrary sinusoidal motion of the other body as well."""
    fit = model.fit()
    base = physical(fit.p)
    H = jacobian(model, fit.p)
    rows = []
    v = orientations(96)
    corr = 1.0 / np.cos(0.5 * np.pi / 96) ** 2
    for p in periods:
        for j, host in enumerate(HOSTS):
            a = template(model, host, [p])[0]
            b = template(model, HOSTS[1 - j], [p])[0]
            X = np.column_stack([H, model.whiten(b)])
            assert np.linalg.matrix_rank(X) == X.shape[1]
            Q = np.linalg.qr(X)[0]
            t = project(model.whiten(a), Q)
            est, edge, low, high = support(t, project(fit.white, Q), v, corr)
            scale = reflex(p, 1.0, base["mass_" + host], base["parallax"])
            best = model.fit(fit.p[:4], extra=np.column_stack([a, b]))
            trial = model.fit(best.p[:4], data=model.y - a @ edge, extra=b)
            rows.append(
                dict(
                    setting="two signals",
                    host=host,
                    day=p,
                    ecc=0.0,
                    phase=0.0,
                    axis_99=high,
                    axis_lo=low,
                    mass_99=high / scale,
                    gain=np.sum((t @ est) ** 2),
                    mass_best=np.linalg.norm(est.reshape(2, 2), 2) / scale,
                    condition=np.linalg.cond(t),
                    n_images=len(model.n),
                    mass_basis_mj=base["mass_" + host],
                    plx=base["parallax"],
                    mas_per_mj=scale,
                    n_phase=1,
                    angle_grid=96,
                    min_phase_bound_mj=high / scale,
                    coarse_grid_change_mj=0.0,
                    edge_delta=trial.white @ trial.white - best.white @ best.white,
                    linear_delta=chi2.ppf(0.99, 4),
                )
            )
    return rows


def stress(model, added, optical, periods):
    phases = []
    rows = detailed(model, "combined", periods, phases)
    # Verify the circular result at the same periods against the independent
    # run that first introduced the FORS2 measurements.
    for r in read("results/fors_bounds.csv"):
        if r["setting"] == "all":
            (w,) = [
                a
                for a in rows
                if a["host"] == r["host"] and a["day"] == float(r["day"]) and a["ecc"] == 0.0
            ]
            np.testing.assert_allclose(float(r["mass_99"]), w["mass_99"], rtol=1.0e-8)
    curve = Correlated(added, optical)
    rows += detailed(curve, "shared calibration", periods, phases)
    big = Projected(added, optical)
    big.sigma[big.ng :] *= 2.0
    rows += detailed(big, "double all image errors", periods, phases)
    rows += both_limits(model, periods)
    save("results/indi_final_bounds.csv", rows)
    save("results/indi_final_phases.csv", phases)


def power(model, periods):
    fit = model.fit()
    base = physical(fit.p)
    info = dict(null=base, stability={h: stability(base, h) for h in HOSTS})
    span = np.ptp(model.year) * YEAR
    grid = 1.0 / np.linspace(1.0 / 180.0, 0.1, 1 + int(np.ceil(6 * span * (0.1 - 1.0 / 180.0))))
    scan = Scan(model, fit, periods=grid)
    for r in read("results/fors_search.csv"):
        if r["lo"] != "10":
            continue
        i = HOSTS.index(r["host"])
        peak = scan.scores[i].argmax()
        np.testing.assert_allclose(
            [grid[peak], scan.scores[i, peak]], [float(r["period"]), float(r["gain"])]
        )
        info[r["noise"]] = dict(threshold_99=float(r["threshold"]))
    injections(scan, info, Path("results"), 4096, 247012, "indi_final", periods)


def main():
    optical = [r for r in read("results/fors_epochs.csv") if r["accepted"] == "True"]
    added = visits()
    model = Projected(added, optical)
    (selected,) = [
        float(r["period"])
        for r in read("results/indi_split_agreement.csv")
        if r["selection"] == "Gaia" and r["host"] == "Ba"
    ]
    periods = [20.0, 30.0, selected, 60.0, 100.0, 180.0]
    stress(model, added, optical, periods)
    power(model, [10.0, *periods[:-1], 150.0, 180.0])


if __name__ == "__main__":
    main()
