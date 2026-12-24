"""Carry low-scoring free-period starts across all the Hipparcos error models."""
import argparse
from pathlib import Path

import binary as b
import hip_joint as joint
import hip_scan as hs
import speckle as sp


def select(rows, tag):
    return min(
        (r for r in rows if r["mode"] == "free" and r["test"] == tag and r["converged"] == "True"),
        key=lambda r: float(r["deviance"]),
    )


def refine(model, start):
    # Restart even stalled initial trials. Preserve every attempt and status.
    for method, budget in [("trf", 600), ("trf", 1200), ("dogbox", 400)]:
        x, res = model.fit(start, max_nfev=budget, method=method)
        r = model.summary(x, res)
        r["deviance"] = r.pop("chi2")
        r["relative_deviance"] = r.pop("chi2_relative")
        yield dict(
            method=method,
            optimality=res.optimality,
            status=res.status,
            radial_overlap=r["pericentre_au"] < r["A_apocentre_au"],
            **r
        )
        if res.success:
            return
        start = x


def run(folder, imaging, out):
    data = b.load(folder)
    rows = sp.compare(sp.published(imaging), data[2])
    scan, _ = hs.load_scans(folder / hs.FILENAME)
    models = dict(joint.models(data, rows, scan))
    old = sp.read_fits(out / "hip_joint.tsv")
    new = sp.read_fits(out / "hip_extra_starts.tsv")
    low = min(new, key=lambda r: float(r["deviance"]))
    table = []

    def solve(tag, source, start):
        for i, row in enumerate(refine(models[tag], b.unpack(start))):
            print(
                tag,
                source,
                i + 1,
                row["converged"],
                *(
                    round(row[k], 5)
                    for k in ("deviance", "P_A_d", "K_A_mps", "e_A", "A_axis_mas", "optimality")
                ),
                flush=True
            )
            table.append(
                dict(
                    test=tag,
                    mode="free",
                    start=source,
                    attempt=i + 1,
                    initial_P_d=float(start["P_A_d"]),
                    **row
                )
            )
        return row

    best = solve("primary", "extra_" + low["trial"], low)
    # Use the same orbital families under all four scan assumptions and the baseline.
    seeds = {
        "extra_refined": best,
        "primary": select(old, "primary"),
        "grouped": select(old, "grouped"),
        "no_hip": select(old, "no_hip"),
    }
    for tag in models:
        for source, r in seeds.items():
            if tag == source or (tag == "primary" and source == "extra_refined"):
                continue
            solve(tag, source, r)
    b.write_table(out / "hip_refined.tsv", table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--imaging", type=Path)
    args = cli.parse_args()
    run(args.data, args.imaging or args.data.parents[2] / "imaging", args.out)
