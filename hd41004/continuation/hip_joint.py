"""Exploratory joint fits replacing the 1991 catalogue datum with Hipparcos-2."""
import argparse
from pathlib import Path
import numpy as np

import binary as b
import hip_scan as hs
import speckle as sp


class JointScans(sp.Student):
    """Student speckle residuals and a profiled Hipparcos scan likelihood."""

    def __init__(self, augmented, scan, beta, rho, scale, link):
        super().__init__(augmented, gamma_width=link)
        self.beta = beta
        self.scan = scan
        self.P = None if scan is None else hs.projector(scan, rho)[0] / scale
        self.nscan = 0 if scan is None else self.P.shape[0]
        self.null = 0.0 if scan is None else np.linalg.norm(self.P @ scan["RES"]) ** 2

    def residual(self, x):
        r = super().residual(x)
        # Explicitly disable the 1991 catalogue row, preserving the shared
        # relative-coordinate layout and the position of the optional penalty.
        n = self.na + self.nb
        r[[n, n + self.rel.shape[1]]] = 0.0
        if self.P is None:
            return r
        wide, inner = hs.templates(self.scan, x, self.beta)
        return np.r_[r, self.P @ (self.scan["RES"] - wide - inner)]

    def summary(self, x, result):
        rec = super().summary(x, result)
        chi = 0.0 if self.P is None else np.sum(result.fun[-self.nscan :] ** 2)
        rec.update(scan_chi2=chi, scan_delta_vs_null=chi - self.null)
        return rec


def models(data, rows, scan):
    # The placeholder Hipparcos catalogue row is disabled for all models.
    aug = sp.augmented(data, (541.0, 33.0, 176.0), rows)
    beta = 1 / (1 + 10 ** (0.4 * 3.68))
    yield "no_hip", JointScans(aug, None, 0.0, 0.0, 1.0, 500.0)
    yield "primary", JointScans(aug, scan, 0.0, 0.0, 1.0, 500.0)
    yield "flux", JointScans(aug, scan, beta, 0.0, 1.0, 500.0)
    yield "grouped", JointScans(aug, scan, beta, 0.5, 1.0, 500.0)
    yield "unlinked", JointScans(aug, scan, 0.0, 0.0, 1.0, None)


def seed_set(fits, mode):
    bank = {}
    for row in fits:
        if row["test"] != "student_link" or row["mode"] != mode or row["converged"] != "True":
            continue
        x = b.unpack(row)
        key = (round(x[6] / 5.0), np.sign(x[11]), np.sign(x[2]), x[7] > 0.8)
        x[[8, 9, 12, 15, 16]] = (x[[8, 9, 12, 15, 16]] + np.pi) % b.TAU - np.pi
        bank.setdefault(key, x)
    return list(bank.values())


def run(folder, imaging, out):
    data = b.load(folder)
    evidence = sp.compare(sp.published(imaging), data[2])
    scan, _ = hs.load_scans(folder / hs.FILENAME)
    archived = sp.read_fits(out / "augmented_fits.tsv")
    table = []
    best = {}
    for tag, model in models(data, evidence, scan):
        for mode, p in [("fixed", 963.0), ("free", None)]:
            seeds = seed_set(archived, mode)
            if mode == "free":
                seeds.extend(b.unpack(row) for row in best[tag, "fixed"][:2])
            if tag in ("grouped", "flux", "unlinked"):
                seeds.append(b.unpack(best["primary", mode][0]))
            fits = b.trials(model, seeds, p)
            best[tag, mode] = fits
            for rec in fits:
                rec["deviance"] = rec.pop("chi2")
                rec["relative_deviance"] = rec.pop("chi2_relative")
                table.append(
                    dict(
                        test=tag,
                        mode=mode,
                        radial_overlap=rec["pericentre_au"] < rec["A_apocentre_au"],
                        **rec
                    )
                )
            print(
                tag,
                mode,
                *(
                    round(fits[0][key], 4)
                    for key in [
                        "deviance",
                        "P_A_d",
                        "K_A_mps",
                        "e_A",
                        "A_axis_mas",
                        "scan_delta_vs_null",
                    ]
                ),
                sum(r["converged"] for r in fits),
                len(fits),
                flush=True
            )
    b.write_table(out / "hip_joint.tsv", table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--imaging", type=Path)
    args = cli.parse_args()
    run(args.data, args.imaging or args.data.parents[2] / "imaging", args.out)
