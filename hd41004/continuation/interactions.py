"""Short-baseline Newtonian check of frozen HD 41004 two-orbit solutions.

The fitted elements are treated as osculating at two different epochs. This
compares predictions only. It does not optimize interacting initial conditions.
"""
import argparse
from pathlib import Path

import numpy as np

import binary as b
import cadence
import hgca
import speckle as sp

MA, MB, PLX = 0.70, 0.40, 25.17
GM = b.TAU ** 2


def relative_outer(x, jd):
    r, v, a, e, E0, esin = b.state(x, MA + MB, PLX)
    r0 = np.linalg.norm(r)
    n = b.TAU * np.sqrt((MA + MB) / a ** 3)
    E = b.kepler(E0 - esin + n * (jd - b.EPOCH) / b.YEAR, e)
    c, s = 1 - np.cos(E - E0), np.sin(E - E0)
    radius = a * (1 - e * np.cos(E))
    f, g = 1 - a * c / r0, (r0 / a * s + esin * c) / n
    fd, gd = -n * a * a * s / (radius * r0), 1 - a * c / radius
    return r * f + v * g, r * fd + v * gd


def state(x, jd):
    # The fitted orbit is the star's reflex motion about the A-system centre.
    # Hold the total mass fixed and split it to realize this semimajor axis.
    p, e, m, om, k, ci, node = x[6:13]
    axis = (MA * (p / b.YEAR) ** 2) ** (1 / 3)
    ratio = b.reflex_axis(x[6:]) / axis
    if not 0 < ratio < 1:
        raise ValueError("Inconsistent inner reflex amplitude")
    masses = np.array([(1 - ratio) * MA, ratio * MA, MB])
    E = b.kepler(m + b.TAU * (jd - b.REF_A) / p, e)
    c, s = np.cos(E), np.sin(E)
    q = np.sqrt(1 - e * e)
    node_dir = np.array([np.sin(node), np.cos(node), 0.0])
    ortho = np.array([np.cos(node) * ci, -np.sin(node) * ci, np.sqrt(1 - ci * ci)])
    major = np.cos(om) * node_dir + np.sin(om) * ortho
    minor = -np.sin(om) * node_dir + np.cos(om) * ortho
    # Direction of the stellar wobble times the full relative orbital size.
    separation = axis * ((c - e) * major + q * s * minor)
    rate = axis * b.TAU * b.YEAR / (p * (1 - e * c)) * (-s * major + q * c * minor)
    pos, vel = relative_outer(x, jd)

    def assemble(wide, inner):
        centre = -MB / (MA + MB) * wide
        return np.array([centre + ratio * inner, centre - (1 - ratio) * inner, centre + wide])

    return masses, assemble(pos, separation), assemble(vel, rate)


def simulation(x, jd, eps):
    import rebound

    sim = rebound.Simulation()
    sim.G = GM
    sim.integrator = "ias15"
    sim.ri_ias15.epsilon = eps
    masses, r, v = state(x, jd)
    for m, (a, d, z), (u, w, k) in zip(masses, r, v):
        sim.add(m=m, x=a, y=d, z=z, vx=u, vy=w, vz=k)
    sim.dt = 0.0001
    return sim


def integrate(x, anchor, times, eps=1.0e-9):
    dates, idx = np.unique(times, return_inverse=True)
    r, v = [np.empty((len(dates), 3, 3)) for _ in range(2)]
    drift = 0.0
    for sign in (-1, 1):
        sim = simulation(x, anchor, eps)
        energy = sim.energy()
        seq = np.flatnonzero(dates < anchor)[::-1] if sign < 0 else np.flatnonzero(dates >= anchor)
        for j in seq:
            sim.integrate((dates[j] - anchor) / b.YEAR)
            drift = max(drift, abs((sim.energy() - energy) / energy))
            r[j] = [p.xyz for p in sim.particles]
            v[j] = [p.vxyz for p in sim.particles]
    return r[idx], v[idx], drift


def cases(base, out):
    bank = hgca.bank(base, out)
    choices = [
        "original_high",
        "original_moderate",
        "original_free",
        "scan_primary_fixed",
        "scan_primary_moderate",
        "scan_primary_free",
        "scan_primary_long",
    ]
    for label in choices:
        yield label, b.unpack(bank[label])
    for file, tag in [("hgca_fits", "A_A"), ("motion_stress", "primary_e80")]:
        rows = sp.read_fits(out / (file + ".tsv"))
        for mode in ("fixed", "free"):
            row = next(
                r
                for r in rows
                if r["test"] == tag and r["mode"] == mode and r["converged"] == "True"
            )
            yield "motion_" + tag + "_" + mode, b.unpack(row)


def diagnostics(x, anchor, dates):
    t = np.concatenate(dates)
    r, v, drift = integrate(x, anchor, t)
    r2, v2, drift2 = integrate(x, anchor, t, 1.0e-11)
    wide, rv = b.outer(t, x, MA + MB, PLX)
    inner = b.reflex(t, x[6:])
    va = -MB / (MA + MB) * rv + b.inner(t, x[6:], b.REF_A)[2]
    vb = MA / (MA + MB) * rv
    diff_a = b.SPEED * v[:, 0, 2] - va
    diff_b = b.SPEED * v[:, 2, 2] - vb
    rel = PLX * ((r[:, 2, :2] - r[:, 0, :2]).T - (wide - inner))
    count = np.cumsum([0] + [len(item) for item in dates])
    a, bb, sky, future = [slice(i, j) for i, j in zip(count[:-1], count[1:])]
    # Allow a common zero point per measured component. The short RV signal
    # of Bb cancels because it is the same in both descriptions.
    W = cadence.project(dates[-1], 1)
    return dict(
        rms_A_mps=np.std(diff_a[a]),
        rms_B_mps=np.std(diff_b[bb]),
        max_sky_mas=np.max(np.linalg.norm(rel[:, sky], axis=0)),
        future_detrended_rms_mps=np.linalg.norm(diff_a[future] @ W) / np.sqrt(len(dates[-1])),
        max_rel_energy_change=max(drift, drift2),
        max_tolerance_delta_mps=np.max(abs(v - v2)) * b.SPEED,
        max_tolerance_delta_mas=np.max(abs(r - r2)) * PLX,
    )


def reference_integration(x, epoch, jd):
    """Independent adaptive Cartesian solver with pairwise accelerations."""
    from scipy.integrate import solve_ivp

    masses, r, v = state(x, epoch)

    def rhs(t, y):
        q = y[:9].reshape(3, 3)
        relative = q[None, :, :] - q[:, None, :]
        d2 = np.sum(relative * relative, axis=2) + np.eye(3)
        accel = GM * np.sum(relative * (masses[None, :] / d2 ** 1.5)[:, :, None], axis=1)
        return np.r_[y[9:], accel.ravel()]

    t = (jd - epoch) / b.YEAR
    result = solve_ivp(
        rhs,
        (0.0, t[-1]),
        np.r_[r.ravel(), v.ravel()],
        t_eval=t,
        method="DOP853",
        rtol=2.0e-13,
        atol=1.0e-15,
    )
    if not result.success:
        raise ValueError(result.message)
    return result.y[:9].T.reshape(-1, 3, 3), result.y[9:].T.reshape(-1, 3, 3)


def periastron_shift(x, epoch, expected, eps=1.0e-11):
    """Time of minimum separation relative to a nearby Keplerian periastron."""
    from scipy.optimize import brentq

    sim = simulation(x, epoch, eps)
    sim.integrate((expected - 10 - epoch) / b.YEAR)

    def radial(offset):
        test = sim.copy()
        test.integrate((expected + offset - epoch) / b.YEAR)
        body = test.particles[1] - test.particles[0]
        return np.dot(body.xyz, body.vxyz)

    if not radial(-10.0) < 0 < radial(10.0):
        raise ValueError("Failed to bracket the minimum separation")
    return brentq(radial, -10.0, 10.0, xtol=1.0e-8)


def gap_check(x, epoch, dates):
    p = x[6]
    ref = b.REF_A - p * x[8] / b.TAU
    expected = ref + p * np.rint((b.REF_A - ref) / p)
    earlier = dates[dates < expected].max()
    later = dates[dates > expected].min()
    shift = periastron_shift(x, epoch, expected)
    change = abs(shift - periastron_shift(x, epoch, expected, 1e-9))
    return dict(
        anchor_jd=epoch,
        previous_rv_jd=earlier,
        next_rv_jd=later,
        nominal_periastron_jd=expected,
        periastron_shift_d=shift,
        interacting_periastron_jd=expected + shift,
        tolerance_delta_d=change,
    )


def events(x, epoch, visits):
    p = x[6]
    ref = b.REF_A - p * x[8] / b.TAU
    labels = [
        "2027-01-01",
        "2027-02-15",
        "2028-02-15",
        "2029-03-15",
        "2030-01-01",
        "2031-02-15",
        "2032-03-15",
    ]
    times = np.array([visits[t] for t in labels])
    r, v, drift = integrate(x, epoch, times, 1.0e-11)
    ri, vi = reference_integration(x, epoch, times)
    verror = np.max(abs(v - vi)) * b.SPEED
    xerror = np.max(abs(r - ri)) * PLX
    if verror > 0.003 or xerror > 0.001:
        raise RuntimeError(f"Cross-check failed: {verror}, {xerror}")
    _, rv = b.outer(times, x, MA + MB, PLX)
    va = -MB / (MA + MB) * rv + b.inner(times, x[6:], b.REF_A)[2]
    for k, (label, t) in enumerate(zip(labels, times)):
        expected = ref + p * np.rint((t - ref) / p)
        shift = periastron_shift(x, epoch, expected) if abs(expected - t) < 40 else None
        yield dict(
            date_utc=label,
            jd=t,
            anchor_jd=epoch,
            nominal_periastron_jd=expected,
            nominal_days_after=t - expected,
            periastron_shift_d=shift,
            delta_A_mps=b.SPEED * v[k, 0, 2] - va[k],
            max_solver_velocity_difference_mps=verror,
            max_solver_sky_difference_mas=xerror,
        )


def run(folder, imaging, base, out):
    import rebound

    data = b.load(folder)
    rows = sp.compare(sp.published(imaging), data[2])
    rel = sp.augmented(data, (541.0, 33.0, 176.0), rows)[2]
    visits = {
        row["date_utc"]: float(row["jd_utc"])
        for row in sp.read_fits(out / "cadence_visibility.tsv")
    }
    future = np.array([visits[name] for name in dict(cadence.schedules())["extended6"]])
    dates = (data[0][0], data[1][0], rel[0, 1:], future)
    table = []
    checks = []
    gap = []
    for name, x in cases(base, out):
        for epoch in (b.REF_A, b.EPOCH):
            row = diagnostics(x, epoch, dates)
            if name == "motion_A_A_free":
                checks.extend(events(x, epoch, visits))
            if name in ("original_high", "original_moderate"):
                gap.append(dict(case=name, **gap_check(x, epoch, dates[0])))
            if (
                row["max_rel_energy_change"] > 1.0e-7
                or row["max_tolerance_delta_mps"] > 0.001
                or row["max_tolerance_delta_mas"] > 0.001
            ):
                raise ValueError(f"Refine numerical integration for {name} at {epoch}")
            print(name, epoch, *(round(a, 5) for a in list(row.values())[:4]), flush=True)
            table.append(dict(case=name, anchor_jd=epoch, P_d=x[6], K_mps=x[10], **row))
    b.write_table(out / "interactions.tsv", table)
    b.write_table(out / "periastron_check.tsv", checks)
    b.write_table(out / "gap_timing.tsv", gap)
    b.save_json(
        out / "interactions.json",
        dict(
            rebound=rebound.__version__,
            integrator="ias15",
            epsilons=[1.0e-9, 1.0e-11],
            samples=[len(t) for t in dates],
            input_sha256=b.provenance(
                [folder / f for f in b.FILES]
                + [imaging / f[0] for f in sp.SOURCES]
                + [base / "fixed.tsv", base / "free.tsv"]
                + [
                    out / (f + ".tsv")
                    for f in [
                        "augmented_fits",
                        "inclination",
                        "hip_joint",
                        "hip_refined",
                        "hgca_fits",
                        "motion_stress",
                        "cadence_visibility",
                    ]
                ]
            ),
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--imaging", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    a = cli.parse_args()
    run(a.data, a.imaging or a.data.parents[2] / "imaging", a.base, a.out)
