"""Run from this directory with python3 run.py --offline after download.py."""
import argparse
import json
from pathlib import Path

from catalog import orbit_table, targets
from download import ROOT, fetch
from physical import N_INJECT, constrained, recovery
from survey import N_NULL, load_visits, prepare, run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--offline", action="store_true")
    p.add_argument(
        "--stage",
        default="all",
        choices=[
            "all",
            "search",
            "constrained",
            "inject",
            "check",
            "field",
            "models",
            "rv",
            "photometry",
            "references",
            "harmonics",
            "modes",
            "integrated",
            "nearby",
            "spectra",
            "literature",
            "combined",
            "combined-longer",
            "sensitivity",
            "mass-scenarios",
            "optimal",
            "windows",
            "shapes",
            "bounds",
            "eccentric",
            "eccentric-predictive",
            "eccentric-joint",
            "eccentric-checks",
            "forecast",
            "resolved",
            "additional",
            "scales",
            "unified",
            "joint-shapes",
            "relative",
            "pair-followup",
            "pair-size",
            "expanded-recovery",
            "additional-bounds",
            "pair-bounds",
            "transits",
            "sips",
            "members",
            "one-cycle",
            "j1726",
            "crowding",
            "long-physics",
            "pairs",
            "cd",
            "correlation",
            "predictive",
            "longer",
            "population",
            "robust",
            "instrument",
            "source-list",
            "plot",
        ],
    )
    p.add_argument(
        "--workers", type=int, default=1, help="Processes for the pair and relative template grids"
    )
    p.add_argument("--draws", type=int, default=N_NULL)
    p.add_argument("--inject", type=int, default=N_INJECT)
    p.add_argument(
        "--model-draws", type=int, help="Paired model calibration (default 99999 for a full run)"
    )
    args = p.parse_args()
    root, out = args.cache, args.out
    out.mkdir(exist_ok=True, parents=True)
    if args.stage not in ("source-list", "plot"):
        files = fetch(root, args.offline)
        (out / "provenance.json").write_text(json.dumps(files, indent=2) + "\n")
        meta = targets(root, out)
        visits, counts, blends = load_visits(root)
        catalog = orbit_table(root)
        audit, samples, shared = prepare(meta, visits, counts, blends, catalog)
        if args.stage in ("all", "search"):
            run(meta, visits, audit, samples, shared, root, out, args.draws)
            from figures import make_profiles

            make_profiles(samples, meta, out)
        if args.stage in ("all", "constrained"):
            constrained(meta, samples, shared, args.draws, out, root / "capped")
        if args.stage in ("all", "inject"):
            summary = json.loads((out / "summary.json").read_text())
            recovery(meta, samples, shared, summary, args.inject, out)
        if args.stage in ("all", "population"):
            from population import population

            population(meta, samples, shared, root, out, min(args.inject, 256))
        if args.stage in ("all", "longer"):
            from extended import longer

            longer(meta, samples, shared, catalog, out, args.draws)
        if args.stage in ("all", "check"):
            from followup import check_peaks
            from scr1845 import joint

            check_peaks(meta, samples, shared, catalog, visits, out, args.draws)
            joint(root, out, min(args.draws, 4999))
            from g196 import test

            test(samples, shared, out, args.draws)
        if args.stage in ("all", "robust"):
            from robust import robustness

            robustness(root, out, meta, samples, catalog, min(args.draws, 4999))
        if args.stage in ("all", "instrument"):
            from robust import instrumental

            instrumental(root, out, meta, samples, shared, args.draws)
        if args.stage in ("all", "field"):
            from long_checks import long_checks

            long_checks(root, out, meta, samples, shared, args.offline, args.draws)
            from fields import field_analysis

            field_analysis(root, out, samples, args.offline)
            from calibrated import check

            check(root, out, meta, samples, shared, args.draws)
            from negative import compare

            compare(root, out, meta)
            from conditional import measure

            measure(out, root, meta, samples, min(args.draws, 4999))
        if args.stage in ("all", "field", "models"):
            from family import compare_models

            n = args.model_draws or (99999 if args.draws == N_NULL else args.draws)
            compare_models(root, out, meta, samples, shared, n)
        if args.stage in ("all", "field", "rv"):
            from velocities import check_rv

            check_rv(root, out, meta, samples)
        if args.stage in ("all", "field", "photometry"):
            from photometry import check_photometry

            check_photometry(root, out, meta, samples, args.offline, args.draws)
        if args.stage in ("all", "references"):
            from references import compare as compare_references

            compare_references(root, out, meta, samples, args.offline)
        if args.stage in ("all", "harmonics"):
            from harmonics import compare as compare_periods

            compare_periods(root, out, meta, samples)
        if args.stage in ("all", "modes"):
            from modes import compare as compare_modes

            compare_modes(root, out, meta, samples)
        if args.stage in ("all", "integrated"):
            from integrated import compare as integrate

            integrate(root, out, meta, samples)
            integrate(root, out, meta, samples, eccentric=True)
        if args.stage in ("all", "predictive"):
            from shared_noise import N_POST
            from shared_noise import check as posterior_predictive

            posterior_predictive(
                root, out, meta, samples, N_POST if args.draws == N_NULL else args.draws
            )
        if args.stage in ("all", "correlation"):
            from correlation import compare as correlations

            correlations(root, out, meta, samples)
        if args.stage in ("all", "nearby"):
            from nearby import process

            process(root, out, meta, args.offline, args.draws, min(args.inject, 256))
        if args.stage in ("all", "spectra"):
            from cool import process as spectra

            spectra(root, out, meta, args.offline, args.draws, min(args.inject, 256))
        if args.stage in ("all", "literature"):
            from literature import process as literature

            literature(root, out, meta, args.offline, args.draws, min(args.inject, 256))
        if args.stage in ("all", "combined"):
            from combined import measure as combine

            combine(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "mass-scenarios"):
            from mass_scenarios import process as masses

            masses(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "optimal"):
            from optimal_search import process as optimal

            optimal(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "bounds"):
            from evidence import process as evidence

            evidence(root, out, meta, samples, shared, args.offline)
        if args.stage in ("all", "eccentric"):
            from eccentric import process as eccentric

            eccentric(root, out, meta, samples, shared, args.draws)
        if args.stage in ("all", "eccentric-predictive"):
            from eccentric_noise import process as eccentric_predictive
            from shared_noise import N_POST

            eccentric_predictive(root, out, samples, N_POST if args.draws == N_NULL else args.draws)
        if args.stage in ("all", "eccentric-joint"):
            from eccentric_joint import process as eccentric_joint

            eccentric_joint(root, out, meta, samples)
        if args.stage in ("all", "eccentric-checks"):
            from eccentric_checks import process as check_eccentric

            check_eccentric(root, out, samples)
        if args.stage in ("all", "forecast"):
            from forecast import process as forecast

            forecast(root, out, samples, shared, args.draws)
        if args.stage in ("all", "windows"):
            from long_sensitivity import process as windows

            windows(
                root, out, meta, samples, shared, args.offline, args.draws, min(args.inject, 256)
            )
        if args.stage in ("all", "sensitivity"):
            from combined import sensitivity

            sensitivity(root, out, meta, samples, shared, args.offline, min(args.inject, 256))
        if args.stage in ("all", "combined-longer"):
            from combined import long_sample

            long_sample(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "one-cycle"):
            from combined import long_sample

            long_sample(root, out, meta, samples, shared, args.offline, args.draws, wide=True)
        if args.stage in ("all", "members"):
            from members import build as member_list
            from members import subsets

            member_list(root, out, args.offline)
            subsets(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "shapes"):
            from survey_shapes import process as survey_shapes

            survey_shapes(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "additional"):
            from additional import process as supplement

            supplement(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "scales"):
            from scales import process as scales

            scales(root, out, meta, samples, shared, args.offline)
        if args.stage in ("all", "resolved"):
            from resolved import process as resolved

            resolved(root, out, args.offline, args.draws)
        if args.stage in ("all", "unified"):
            from unified import process as unify

            unify(root, out, meta, samples, shared, args.offline, args.draws)
        if args.stage in ("all", "joint-shapes"):
            from joint_shapes import process as joint_search

            joint_search(root, out, args.draws, args.workers)
        if args.stage in ("all", "relative"):
            from relative import process as relative_search

            relative_search(root, out, args.draws, args.workers)
        if args.stage in ("all", "pair-followup"):
            from pair_followup import process as pair_followup

            pair_followup(root, out, args.draws)
        if args.stage in ("all", "pair-size"):
            from pair_size import process as pair_sizes

            pair_sizes(root, out, args.draws)
        if args.stage in ("all", "expanded-recovery"):
            from expanded_sensitivity import run as expanded_recovery

            expanded_recovery(root, out, meta, samples, shared, args.offline, min(args.inject, 256))
        if args.stage in ("all", "additional-bounds"):
            from expanded_sensitivity import extra_bounds

            extra_bounds(root, out)
        if args.stage in ("all", "pair-bounds"):
            from pair_bounds import process as pair_bounds

            pair_bounds(root, out)
        if args.stage in ("all", "transits"):
            from transit_series import process as transits

            transits(root, out, meta, samples, shared, args.offline)
        if args.stage in ("all", "sips"):
            from sips import process as sips

            sips(root, out, args.draws, min(args.inject, 256))
        if args.stage in ("all", "j1726"):
            from j1726 import process as j17

            j17(root, out, args.offline, args.draws)
        if args.stage in ("all", "crowding"):
            from crowding import process as check_imaging

            check_imaging(root, out, args.offline)
            from neighbour_flux import process as check_field_stars

            check_field_stars(root, out, args.offline, args.draws)
        if args.stage in ("all", "cd"):
            from paired_astrometry import run_cd

            run_cd(root, out, meta, visits, args.offline, args.draws)
        if args.stage in ("all", "pairs"):
            from paired_astrometry import run as pair_checks

            pair_checks(out, meta, samples, catalog, args.draws)
        if args.stage in ("all", "long-physics"):
            from long_physics import compare as fit_long

            fit_long(root, out, meta, samples)
    if args.stage in ("all", "source-list"):
        from source_list import build as source_list

        source_list(out)
    if args.stage in ("all", "plot"):
        from explorer import render as render_explorer
        from figures import render

        render(out)
        render_explorer(out)


if __name__ == "__main__":
    main()
