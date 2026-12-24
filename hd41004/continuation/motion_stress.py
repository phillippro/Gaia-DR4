"""Refit the primary-motion scenario under an illustrative centroid bias and e cap."""
import argparse
from pathlib import Path
import numpy as np
import binary as b
import hgca
import hgca_joint as joint
import speckle as sp


def bias(out):
    # Reference shift kept fixed across fits. This tests sensitivity to a
    # plausible size of the bias, without claiming a calibrated correction.
    row = next(
        r
        for r in sp.read_fits(out / "hgca_blend.tsv")
        if r["orbit"] == "scan_primary_fixed"
        and r["psf"] == "matched"
        and r["model"] == "single"
        and float(r["B_over_A"]) == 0.05625
    )
    return np.array([float(row["delta_" + k + "_masyr"]) for k in ["east", "north"]])


def run(folder, catalogue, imaging, out, base):
    model = dict(joint.models(folder, catalogue, imaging))["A_A"]
    observed = model.d.copy()
    shift = bias(out)
    fixed, free = joint.seeds(out, base)
    table = []
    nested = {}
    for tag, offset, cap in [
        ("primary_e80", np.zeros(2), 0.80),
        ("shift_e80", shift, 0.80),
        ("shift", shift, 0.95),
    ]:
        model.d = observed - offset
        for mode, p in [("fixed", 963.0), ("free", None)]:
            if p:
                starts = [fixed[i] for i in (0, 1, 2, 4)]
            else:
                starts = free[:4] + [b.unpack(best)]
            if tag == "shift":
                starts.append(nested[mode])
            rows = b.trials(model, starts, p, cap)
            current = min(rows, key=lambda r: r["chi2"])
            if not current["converged"]:
                x, res = model.fit(b.unpack(current), p, cap, max_nfev=800)
                rows.append(model.summary(x, res))
            rows.sort(key=lambda r: (not r["converged"], r["chi2"]))
            best = rows[0]
            if tag == "shift_e80":
                nested[mode] = b.unpack(best)
            for r in rows:
                r["deviance"] = r.pop("chi2")
                r["relative_deviance"] = r.pop("chi2_relative")
                table.append(
                    dict(
                        test=tag,
                        mode=mode,
                        emax=cap,
                        shift_east=offset[0],
                        shift_north=offset[1],
                        **r
                    )
                )
            print(
                tag,
                mode,
                *(
                    round(best[k], 4)
                    for k in [
                        "deviance",
                        "hgca_chi2",
                        "P_A_d",
                        "K_A_mps",
                        "e_A",
                        "cos_i_A",
                        "A_axis_mas",
                        "pericentre_au",
                    ]
                ),
                sum(r["converged"] for r in rows),
                len(rows),
                flush=True
            )
    b.write_table(out / "motion_stress.tsv", table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--hgca", type=Path)
    cli.add_argument("--imaging", type=Path)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(
        args.data,
        args.hgca or args.data.parents[1] / hgca.NAME,
        args.imaging or args.data.parents[2] / "imaging",
        args.out,
        args.base,
    )
