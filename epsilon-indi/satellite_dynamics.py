"""Finite Newtonian checks of hypothetical reflex fits. No detection inference."""
import numpy as np
import pandas as pd
import rebound

from indi_model import EPOCH, kepler, physical
from satellite import YEAR


def lift(matrix, mirror):
    """Complete a 2D projected ellipse to an orthonormal 3D orbit basis."""
    projected = matrix/np.linalg.svd(matrix, compute_uv=False)[0]
    w, v = np.linalg.eigh(np.eye(2) - projected.T@projected)
    axes = np.vstack((projected, mirror*v[:, -1]*np.sqrt(max(w[-1], 0))))
    np.testing.assert_allclose(axes.T@axes, np.eye(2), atol=1e-10)
    return axes


def initial(p, row, mirror):
    """Use the null outer elements, split one subsystem into two point masses."""
    binary = physical(p)
    host = row.host
    inner = binary["mass_"+host]/1047.35
    small = row.apparent_mj/1047.35
    if not 0 < small < inner:
        raise ValueError("Mass incompatible with the outer system")
    other = binary["mass_"+("Bb" if host == "Ba" else "Ba")]/1047.35
    period = row.refined_day/YEAR
    ain = (period**2*inner)**(1/3)
    # Observed displacement is the host's reflex. The companion lies opposite.
    inner_axes = -lift(np.array([[row.cos_E, row.sin_E], [row.cos_N, row.sin_N]]), mirror)
    r1 = ain*inner_axes[:, 0]
    v1 = (2*np.pi*ain/period)*inner_axes[:, 1]
    outer_axes = lift(p[9:13].reshape(2, 2), 1) * (1 if host == "Ba" else -1)
    P, e, tp = p[:3]
    aout = binary["a"]/binary["parallax"]
    x, y = kepler(np.array([EPOCH]), P, e, tp)
    cosE = x[0]+e
    sinE = y[0]/np.sqrt(1-e**2)
    r2 = aout * (outer_axes @ [x[0], y[0]])
    v2 = aout*2*np.pi/P/(1-e*cosE) * (outer_axes @ [-sinE, np.sqrt(1-e**2)*cosE])
    sim = rebound.Simulation()
    sim.G = 4*np.pi**2
    for mass, pos, vel in [(inner-small, -r1*small/inner, -v1*small/inner),
                           (small, r1*(1-small/inner), v1*(1-small/inner)), (other, r2, v2)]:
        sim.add(m=mass, x=pos[0], y=pos[1], z=pos[2], vx=vel[0], vy=vel[1], vz=vel[2])
    sim.move_to_com()
    c = np.dot(np.cross(*inner_axes.T), np.cross(*outer_axes.T))
    return sim, ain, np.rad2deg(np.arccos(np.clip(c, -1, 1)))


def integrate(p, row, mirror, steps, cycles=100):
    sim, a0, mutual = initial(p, row, mirror)
    if steps:
        sim.integrator = "whfast"
        sim.ri_whfast.safe_mode = 0
        sim.dt = row.refined_day/YEAR/steps
    else:
        # Check the eccentric 54.7-day scenario with adaptive close-pericentre steps.
        sim.integrator = "ias15"
        sim.dt = row.refined_day/YEAR/48
    energy0 = sim.energy()
    max_e = max_da = drift = 0.
    min_peri = a0
    status = "bound_over_test"
    for t in np.linspace(0, cycles*p[0], 20*cycles+1)[1:]:
        sim.integrate(t, exact_finish_time=int(not steps))
        sim.synchronize()
        inner, wide = sim.orbits()
        if not np.isfinite([inner.a, inner.e, wide.a, wide.e, sim.energy()]).all():
            raise ValueError("Nonfinite integration")
        drift = max(drift, abs(sim.energy()/energy0-1))
        max_e = max(max_e, inner.e)
        max_da = max(max_da, abs(inner.a/a0-1))
        min_peri = min(min_peri, inner.a*(1-inner.e))
        if inner.e >= 1 or wide.e >= 1 or inner.a <= 0 or wide.a <= 0:
            status = "unbound"
            break
        if inner.a*(1+inner.e) >= wide.a*(1-wide.e):
            status = "hierarchy_lost"
            break
    return dict(host=row.host, period_d=row.refined_day, mass_scenario_mj=row.apparent_mj,
                mirror=mirror, mutual_deg=mutual, steps_per_inner=steps, integrator=sim.integrator,
                years=sim.t, initial_a_au=a0,
                max_e=max_e, max_fractional_da=max_da, min_pericentre_au=min_peri,
                max_relative_energy_drift=drift, status=status, rebound=rebound.__version__)


def run(out, p):
    peaks = pd.read_csv(out / "peaks.csv")
    gaia = pd.read_csv(out / "gaia_peaks.csv")
    # Top two-host diagnostic periods and the strongest lower mass Gaia-only Ba mode.
    choices = [("joint", peaks[peaks["rank"] == 1]),
               ("gaia_only", gaia[(gaia.apparent_mj < 13) & (gaia.host == "Ba")].head(1))]
    rows = []
    for sample, selected in choices:
        for row in selected.itertuples():
            for mirror in (-1, 1):
                for steps in ((24, 48) if sample == "joint" else (24, 48, 0)):
                    result = integrate(p, row, mirror, steps)
                    rows.append(dict(sample=sample, **result))
                    print(sample, row.host, mirror, steps, result["status"], result["max_e"], flush=True)
    pd.DataFrame(rows).to_csv(out / "dynamics.csv", index=False)
