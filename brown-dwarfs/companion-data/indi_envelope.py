"""Conditional sensitivity of the updated NACO fit to eccentric companions.

At each period, eccentricity and time of periastron, the projected orbit is
linear in its four Thiele-Innes constants. Retain the envelope over a sampling
of periastron times. No maximum over different periods is used for inference.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from indi_bounds import PERIODS, project
from indi_follow import make, visits
from indi_model import EPOCH, physical
from inventory import save
from orbit_bounds import orientations, support
from orbits import xy
from satellite import HOSTS, YEAR, jacobian, reflex, template


def orbit_basis(m, p, e, phases):
    t = (m.year - EPOCH) * YEAR
    x, y = xy(t[None, :], p, e, phases[:, None])
    nodes, weight = np.polynomial.legendre.leggauss(8)
    width = np.tile(m.n.width_d.to_numpy(), 2)
    times = t[m.ng :, None] + 0.5 * width[:, None] * nodes
    a, b = xy(times[None, :, :], p, e, phases[:, None, None])
    x[:, m.ng :] = a @ (0.5 * weight)
    y[:, m.ng :] = b @ (0.5 * weight)
    return np.stack([m.u * x, m.u * y, m.v * x, m.v * y], axis=2)


def host_terms(m, orbit, host):
    rows = (m.g.host == host).to_numpy()
    sign = 1.0 if host == "Bb" else -1.0
    mask = np.r_[rows, np.repeat(sign, len(m.n) * 2)]
    return orbit * mask[None, :, None]


def detailed(m, tag, periods, curves):
    f = m.fit()
    ref = physical(f.p)
    H = jacobian(m, f.p)
    Q = np.linalg.qr(H)[0]
    n = 96
    v = orientations(n)
    factor = 1.0 / np.cos(0.5 * np.pi / n) ** 2
    y = project(f.white, Q)
    out = []
    for p in periods:
        eccentricities = (
            [0.0, 0.3, 0.6]
            if tag == "combined" and p in (10.0, 20.0, 30.0, 60.0, 100.0, 150.0, 180.0)
            else [0.0]
        )
        for e in eccentricities:
            phases = np.arange(64) / 64.0 if e else np.array([0.0])
            wave = orbit_basis(m, p, e, phases)
            for h in HOSTS:
                k = reflex(p, 1.0, ref["mass_" + h], ref["parallax"])
                bank = host_terms(m, wave, h)
                if not e:
                    np.testing.assert_allclose(bank, template(m, h, [p]), atol=1.0e-10)
                maxima = []
                for j, (phase, a) in enumerate(zip(phases, bank)):
                    X = project(m.whiten(a), Q)
                    b, edge, low, hi = support(X, y, v, factor)
                    item = dict(
                        setting=tag,
                        host=h,
                        day=p,
                        ecc=e,
                        phase=phase,
                        axis_99=hi,
                        axis_lo=low,
                        mass_99=hi / k,
                        gain=np.sum((X @ b) ** 2),
                        mass_best=np.linalg.norm(b.reshape(2, 2), 2) / k,
                        condition=np.linalg.cond(X),
                        n_images=len(m.n),
                        mass_basis_mj=ref["mass_" + h],
                        plx=ref["parallax"],
                        mas_per_mj=k,
                    )
                    curves.append(item)
                    maxima.append((hi, j, edge, item))
                _, j, edge, item = max(maxima, key=lambda t: t[0])
                a = bank[j]
                opt = m.fit(f.p, extra=a)
                constrained = m.fit(opt.p[:4], data=m.y - a @ edge)
                delta = constrained.white @ constrained.white - opt.white @ opt.white
                coarse = max(k[0] for k in maxima[::2])
                out.append(
                    dict(
                        **item,
                        n_phase=len(phases),
                        angle_grid=n,
                        min_phase_bound_mj=min(r[0] for r in maxima) / k,
                        coarse_grid_change_mj=(item["axis_99"] - coarse) / k,
                        edge_delta=delta,
                        linear_delta=chi2.ppf(0.99, 4)
                    )
                )
        if p in (10.0, 20.0, 30.0, 60.0, 100.0, 180.0):
            print(tag, p, np.round([r["mass_99"] for r in out if r["day"] == p], 3), flush=True)
    return out


def main(pilot=False):
    folder = Path("scratch" if pilot else "results")
    rows = visits(folder / "indi_extra.csv", pilot)
    curves = []
    combined = detailed(make(rows), "combined", [20.0, 100.0] if pilot else PERIODS, curves)
    if not pilot:
        for name, params in [
            ("seasonal", dict(seasonal=True)),
            ("extra errors doubled", dict(factor=2.0)),
            ("DR4 calibration", dict(method="dr4_")),
            ("no colour correction", dict(method="no_colour_")),
            ("Moffat", dict(method="core_")),
        ]:
            combined.extend(
                detailed(make(rows, **params), name, [20.0, 30.0, 60.0, 100.0, 180.0], curves)
            )
    save(folder / "indi_ellipses.csv", combined)
    save(folder / "indi_ellipse_phases.csv", curves)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot", action="store_true")
    main(parser.parse_args().pilot)
