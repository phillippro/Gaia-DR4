"""Finite-duration Newtonian screen of selected frozen HD 41004 configurations."""
import argparse
from pathlib import Path

import numpy as np

import binary as b
import interactions as dyn


def screen(x, eps, years=5000, direction=1, extended=False, anchor=b.EPOCH):
    import rebound

    if years < 5 or years % 5 != 0 or direction not in (-1, 1):
        raise ValueError("Use a positive multiple of five years and a direction of ±1")
    sim = dyn.simulation(x, anchor, eps)
    # Stop if the model would require short-range physics or if the hierarchy
    # has changed drastically. These are numerical boundaries, not radii of stars.
    sim.exit_min_distance = 0.01
    sim.exit_max_distance = 10000.0 if extended else 1000.0
    e0 = sim.energy()
    a0 = sim.particles[1].orbit(primary=sim.particles[0]).a
    err, delta, emax, minq = 0.0, 0.0, 0.0, np.inf
    end = "horizon"
    pair = "none"
    dmin = np.inf
    for year in range(0, years + 1, 5):
        try:
            sim.integrate(float(year * direction))
        except rebound.Encounter:
            end = "approach"
        except rebound.Escape:
            end = "distance"
        err = max(err, abs(sim.energy() / e0 - 1))
        orb = sim.particles[1].orbit(primary=sim.particles[0])
        delta = max(delta, abs(orb.a / a0 - 1))
        emax = max(emax, orb.e)
        minq = min(minq, orb.a * (1 - orb.e))
        for label, i, j in [("A_Ab", 0, 1), ("A_B", 0, 2), ("Ab_B", 1, 2)]:
            d = np.linalg.norm((sim.particles[i] - sim.particles[j]).xyz)
            if d < dmin:
                dmin = d
                pair = label
        if end != "horizon":
            break
    if err > 1.0e-6:
        raise ValueError("Check conservation of energy")
    row = dict(
        epsilon=eps,
        elapsed_yr=sim.t,
        stop=end,
        closest_sampled_pair=pair,
        closest_sampled_au=dmin,
        min_inner_osculating_q_au=minq,
        max_inner_osculating_e=emax,
        max_fractional_axis_change=delta,
        max_relative_energy_change=err,
    )
    if extended:
        # Jacobi coordinates for the original hierarchy. Instantaneous binding
        # is only a diagnostic in the vicinity of a strong encounter.
        inner, outer = sim.orbits()
        row.update(
            final_inner_a_au=inner.a,
            final_inner_e=inner.e,
            final_outer_a_au=outer.a,
            final_outer_e=outer.e,
            final_outer_r_au=outer.d,
            final_outer_v_auyr=outer.v,
            final_max_barycentric_r_au=max(np.linalg.norm(p.xyz) for p in sim.particles),
        )
    return row


def long_orbits(cases, out, anchor=b.EPOCH):
    """Check both time directions when 5000 yr is less than one initial period."""
    rows = []
    for label, x in cases:
        if anchor == b.REF_A and label != "original_free":
            # Post-hoc check of the unbound endpoints for the 1449-day fit.
            continue
        mass = dyn.MA + dyn.MB
        a = b.state(x, mass, dyn.PLX)[2]
        period = np.sqrt(a ** 3 / mass)
        if period <= 5000:
            continue
        horizon = 5 * int(np.ceil(3 * period / 5))
        for direction in (1, -1):
            for eps in (1.0e-9, 1.0e-11):
                row = screen(x, eps, horizon, direction, extended=True, anchor=anchor)
                rows.append(
                    dict(
                        case=label,
                        anchor_jd=anchor,
                        initial_period_yr=period,
                        target_yr=direction * horizon,
                        **row
                    )
                )
                print(
                    label,
                    eps,
                    row["stop"],
                    round(row["elapsed_yr"], 3),
                    round(row["final_inner_e"], 5),
                    round(row["final_outer_e"], 5),
                    flush=True,
                )
    filename = "long_epoch_check.tsv" if anchor == b.REF_A else "long_orbits.tsv"
    b.write_table(out / filename, rows)


def run(cases, out):
    rows = []
    for label, x in cases:
        for eps in [1.0e-9, 1.0e-11]:
            row = screen(x, eps)
            rows.append(dict(case=label, **row))
            print(
                label,
                eps,
                row["stop"],
                round(row["elapsed_yr"], 3),
                row["closest_sampled_pair"],
                round(row["min_inner_osculating_q_au"], 5),
                round(row["max_fractional_axis_change"], 5),
                flush=True,
            )
    b.write_table(out / "encounters.tsv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--long", action="store_true", help="Extend only the long-period cases")
    mode.add_argument(
        "--epoch-check", action="store_true", help="Repeat the 1449-day case at JD 2452500"
    )
    args = cli.parse_args()
    configs = dyn.cases(args.base, args.out)
    if args.long or args.epoch_check:
        long_orbits(configs, args.out, b.REF_A if args.epoch_check else b.EPOCH)
    else:
        run(configs, args.out)
