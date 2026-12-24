"""Local inclination profiles at 963 d under two offset assumptions."""
import argparse
from pathlib import Path

import numpy as np

import binary as b
import speckle as sp


def seeds(fits, model):
    # Keep one start per sign of z, orbital sense and eccentricity branch.
    # Wrap angles away from optimizer limits. Both senses are tried at each |cos i|.
    seen = {}
    for r in fits:
        if r["test"] != model or r["mode"] != "fixed" or r["converged"] != "True":
            continue
        x = b.unpack(r)
        x[[8, 9, 12, 15, 16]] = (x[[8, 9, 12, 15, 16]] + np.pi) % b.TAU - np.pi
        key = (np.sign(x[2]), np.sign(x[11]), x[7] > 0.8)
        seen.setdefault(key, x)
    return list(seen.values())


def run(folder, hip_path, imaging, out):
    data = b.load(folder)
    hip = sp.audit.hipparcos(hip_path)
    rows = sp.compare(sp.published(imaging), data[2])
    fits = sp.read_fits(out / "augmented_fits.tsv")
    outputs = []
    for label, model in sp.alternatives(data, hip, rows):
        if label not in ("student", "student_link"):
            continue
        starts = seeds(fits, label)
        winners = []
        for ci in [0.0, 0.5, np.sqrt(0.5), np.sqrt(0.75), np.cos(np.radians(15.0)), 0.985]:
            trials = []
            for start in starts:
                x, result = model.fit(start, 963.0, cos_i=np.sign(start[11]) * ci, max_nfev=350)
                trial = model.summary(x, result)
                trial["deviance"] = trial.pop("chi2")
                trial["relative_deviance"] = trial.pop("chi2_relative")
                trials.append(trial)
            ok = [f for f in trials if f["converged"]]
            winner = min(ok, key=lambda f: f["deviance"])
            winners.append(
                dict(
                    test=label,
                    folded_deg=np.degrees(np.arccos(ci)),
                    attempts=len(trials),
                    successes=len(ok),
                    **winner
                )
            )
            print(
                label,
                round(ci, 4),
                *(round(winner[k], 4) for k in ["deviance", "A_axis_mas", "K_A_mps", "e_A"]),
                flush=True
            )
        low = min(w["deviance"] for w in winners)
        outputs.extend(dict(**w, delta_deviance=w["deviance"] - low) for w in winners)
    b.write_table(out / "inclination.tsv", outputs)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hip", type=Path)
    cli.add_argument("--imaging", type=Path)
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(
        args.data,
        args.hip or args.data.parent / "hip1" / "hip1.csv",
        args.imaging or args.data.parents[2] / "imaging",
        args.out,
    )
