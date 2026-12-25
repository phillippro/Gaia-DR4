"""Reproduce the analysis with the frozen input snapshots. No network calls."""
import argparse
import json
import os
import platform
import shlex
import subprocess
import sys
import time
from importlib.metadata import version
from pathlib import Path

STAGES = {
    "survey": [
        "rv_archive",
        "samplecheck",
        "host_controls",
        "archives",
        "blake",
        "sdss",
        "optical",
        "primary",
        "gaia_spectra",
        "stellar_rv",
        "j0844",
    ],
    "velocities": [
        "spectra",
        "reduce_uv",
        "rv1510",
        "uvextra",
        "gj_sensitivity",
        "power",
        "nirspec",
        "nircheck",
    ],
    "imaging": [
        "ground",
        "ground_test",
        "directed",
        "ao196",
        "vista",
        "sm_check",
        "vframes",
        "vframes --paw",
        "vtest",
        "vcontrol",
    ],
    "al": [
        "aljoint",
        "al_profile",
        "al_profile --delete",
        "al_holdout",
        "al_null",
        "al_short",
        "al_cap",
        "al_sample",
        "al_plan",
        "al_light",
    ],
    "binary": [
        "measure",
        "indi",
        "indi_power",
        "indi_primary",
        "legacy",
        "legacy_rv",
        "jband",
        "luhman",
    ],
    "spectroscopy": [
        "crires_input",
        "calibrate",
        "cd_velocity",
        "cd_refine",
        "cd_check",
        "cd_earth",
        "cr_pairs",
        "slitcheck",
    ],
    "joint": ["marginal", "whole", "gj_joint", "gj_phase"],
    "sips": ["sips_rv", "sips_stress"],
    "luhman": ["lcr_lock", "lcr_rv", "lcr_test", "lcr_joint", "lcr_fast", "lcr_limits"],
    "southern": [
        "uv_repeat",
        "uv_atmosphere",
        "hires_reduce",
        "hires_rv",
        "koe_joint",
        "j0219",
        "gh_extract",
        "gh_screen",
    ],
    "scr": [
        "scr_astro",
        "scr_history",
        "scr_sdi",
        "scr_analysis",
        "scr_search",
        "scr_visual",
        "scr_limits",
        "scr_mass",
        "scr_eccentric",
        "scr_audit",
        "scr_repeat",
        "scr_slits",
        "scr_extract",
        "scr_velocity",
        "scr_primary",
    ],
    "timing": ["indi_timing", "indi_bounds"],
    "naco": [
        "indi_colour",
        "indi_psf",
        "indi_registration",
        "indi_plate",
        "indi_extra",
        "indi_follow",
        "indi_envelope",
    ],
    "fors": ["fors_input", "fors_field", "fors_pair", "fors_epochs", "fors_orbit"],
    "external": ["indi_audit", "wise", "gaia_transits", "readings", "rv_bounds", "rv_eccentric"],
    "separate": ["indi_split"],
    "sensitivity": ["indi_complete"],
    "joint_limits": ["joint_limits"],
    "benchmark": ["luhman_edge"],
    "report": ["targets", "mass_table", "figures", "explorer", "verify"],
}


def environment():
    return dict(
        python=platform.python_version(),
        platform=platform.platform(),
        packages={
            k: version(k)
            for k in (
                "numpy",
                "scipy",
                "numba",
                "pandas",
                "astropy",
                "pyerfa",
                "emcee",
                "matplotlib",
                "markdown",
                "beautifulsoup4",
            )
        },
    )


def run(stages=STAGES):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "stages", nargs="*", help="Space-separated groups. Default runs all in dependency order."
    )
    ap.add_argument("--list", action="store_true", help="Print defined stages and stop")
    ap.add_argument(
        "--keep-going", action="store_true", help="Diagnose failures in independent groups"
    )
    ap.add_argument("--log", default="scratch/replay", help="Directory for per-script output")
    opts = ap.parse_args()
    if opts.list:
        for key, scripts in stages.items():
            print(key, " → ".join(scripts))
        return
    order = opts.stages or list(stages)
    if set(order) - set(stages):
        ap.error("Available stages are " + ", ".join(stages))
    os.chdir(Path(__file__).resolve().parent)
    if not opts.stages and stages is STAGES and Path("queries.jsonl").exists() and not Path("input/lcr_spectra.npz").is_file():
        ap.error("The full survey replay needs the complete spectroscopy and detector archive. "
                 "In a Git checkout run ./run.sh --quick or python3 replay_indi.py scratch/indi.")
    dest = Path(opts.log)
    dest.mkdir(parents=True, exist_ok=True)
    for d in ["results", "scratch", "figures", "scratch/mpl-cache"]:
        Path(d).mkdir(exist_ok=True)
    env = os.environ.copy()
    for var in [
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    ]:
        env[var] = "1"
    env.update(
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(Path("scratch/mpl-cache").resolve()),
        PYTHONHASHSEED="0",
        PYTHONUNBUFFERED="1",
    )
    rec = dict(environment=environment(), stages=order, steps=[])
    failed = []
    for key in order:
        for script in stages[key]:
            label = script.replace(" --", "_")
            path = dest / (label + ".log")
            print(f"{key:13s} {script:25s}", end=" ", flush=True)
            name, *args = shlex.split(script)
            t0 = time.monotonic()
            with path.open("w") as log:
                p = subprocess.run(
                    [sys.executable, name + ".py", *args],
                    env=env,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            elapsed = round(time.monotonic() - t0, 2)
            rec["steps"].append(
                dict(stage=key, script=script, seconds=elapsed, status=p.returncode)
            )
            (dest / "run.json").write_text(json.dumps(rec, indent=2) + "\n")
            print(f"{elapsed:8.2f} s", "ok" if not p.returncode else "FAILED", flush=True)
            if p.returncode:
                failed.append(script)
                print(path.read_text(errors="replace")[-1000:], flush=True)
                if not opts.keep_going:
                    raise SystemExit("See " + str(path))
    if failed:
        raise SystemExit("Failed scripts " + ", ".join(failed))


if __name__ == "__main__":
    run()
