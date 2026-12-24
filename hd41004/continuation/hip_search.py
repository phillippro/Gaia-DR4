"""Check the free-period scan fit from distinct primary-RV starting curves."""
import argparse
from pathlib import Path
import numpy as np
import binary as b
import hip_joint as hj
import hip_scan as hs
import speckle as sp


def new_seeds(bank, reference):
    # Stratified in RV period. The RV posterior only proposes initial values.
    # Start from both line-of-sight signs and change the orbital orientation.
    rng = np.random.default_rng(355)
    for target in (650, 740, 825, 905, 963, 1055, 1150, 1250, 1360, 1460, 1550):
        indices = np.argsort(abs(bank[:, 0] - target))[:64]
        for sign in (-1.0, 1.0):
            p, e, phase, omega, k = bank[rng.choice(indices)]
            x = reference.copy()
            x[2] = sign * 60.0
            x[5] = 0.0
            x[6:13] = [p, e, -b.TAU * phase, omega, k, sign * 0.55, rng.uniform(-np.pi, np.pi)]
            yield x


def run(data, imaging, out, work):
    snapshot = b.load(data)
    rows = sp.compare(sp.published(imaging), snapshot[2])
    scan, _ = hs.load_scans(data / hs.FILENAME)
    primary = dict(hj.models(snapshot, rows, scan))["primary"]
    starts = hj.seed_set(sp.read_fits(out / "augmented_fits.tsv"), "fixed")
    with np.load(work / "draws.npz") as draws:
        seeds = list(new_seeds(draws["free42"], starts[0]))
    records = []
    for i, start in enumerate(seeds):
        x, res = primary.fit(start, max_nfev=300)
        r = primary.summary(x, res)
        r["deviance"] = r.pop("chi2")
        r["relative_deviance"] = r.pop("chi2_relative")
        records.append(
            dict(
                trial=i + 1,
                start_period_d=start[6],
                start_z_au=start[2],
                radial_overlap=r["pericentre_au"] < r["A_apocentre_au"],
                **r
            )
        )
        print(
            i + 1,
            res.success,
            *(round(r[k], 4) for k in ["deviance", "P_A_d", "K_A_mps", "e_A"]),
            flush=True
        )
    records.sort(key=lambda r: (not r["converged"], r["deviance"]))
    b.write_table(out / "hip_extra_starts.tsv", records)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--work", type=Path, default=Path("work/rv"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--imaging", type=Path)
    args = cli.parse_args()
    run(args.data, args.imaging or args.data.parents[2] / "imaging", args.out, args.work)
