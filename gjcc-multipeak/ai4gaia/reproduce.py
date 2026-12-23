"""Recompute AI4Gaia report tables offline from the public v0.6 files.

Default mode compares in memory. --out writes copies to a new directory.
No model loading, external data, network or orbit refits are required.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V06 = HERE.parent / "v06"
sys.path.insert(0, str(V06))
from compact import choose  # Same native false-alarm budget and score-tie rule.


def require(ok, message):
    if not ok:
        raise ValueError(message)


def select_draws(layout):
    """Replay the two leading log-uniform draws in science/inject.py, make().

    Trial blocks within a host are synthetic/empirical controls, then
    synthetic/empirical dark companions. Only the positive trial IDs enter.
    """
    periods = np.log([10., 100., 365.25, 1000., 2000., 4000.])
    masses = np.log([1., 13., 80., 200., 500., 1000.])
    rows = []
    for host in layout.itertuples(index=False):
        rng = np.random.default_rng(np.random.SeedSequence([619122026, host.source_id]))
        cells = np.fromstring(host.cells, dtype=int, sep=" ")
        n = len(cells)
        require(n == host.n_geom, "Invalid geometry count")
        p, m = np.divmod(cells, 5)
        days = np.exp(rng.uniform(periods[p], periods[p + 1]))
        mj = np.exp(rng.uniform(masses[m], masses[m + 1]))
        ix = np.flatnonzero((days >= 300) & (days < 3000) & (mj >= 15) & (mj < 35))
        for offset in (2*n, 3*n):
            rows.extend((host.source_id, int(j) + offset, host.distance_pc) for j in ix)
    return pd.DataFrame(rows, columns=["source_id", "trial", "distance_pc"])


def trial_tables(obs):
    folder = V06 / "counts"
    hashes = json.loads((folder / "manifest.json").read_text())["files"]
    require(len(hashes) == 12, "Expected 12 sky regions")
    parts = []
    for name, digest in hashes.items():
        path = folder / name
        require(sha256(path.read_bytes()).hexdigest() == digest, f"Checksum failed for {name}")
        parts.append(pd.read_parquet(path))
    trials = pd.concat(parts, ignore_index=True)
    del parts
    keys = ["source_id", "trial"]
    require(len(trials) == 2_000_000 and not trials.duplicated(keys).any(), "Bad trial keys")
    pos = trials.positive.to_numpy(bool)
    require(pos.sum() == 1_000_000, "Unexpected number of positive trials")
    # Choose once across all controls. Never recalibrate on the selected subsample.
    matches = choose(trials, pos)
    for tag, take in matches.items():
        require((take & ~pos).sum() == 211, f"Alarm budget differs for {tag}")
        trials[tag + "_p5"] = take & pos & (trials[tag + "_hit"].values > 0)
    trials["flag"] = matches["v6"]
    grid = trials[pos].groupby(["p_bin", "m_bin"]).agg(
        trials=("flag", "size"), flags_v6=("flag", "sum"), oo_p5=("oo_p5", "sum"),
        v5_p5=("v5_p5", "sum"), v6_p5=("v6_p5", "sum")).reset_index()
    require(len(grid) == 25 and grid.trials.eq(40000).all(), "Unexpected mass/period cells")
    require(grid.v6_p5.sum() == 287919, "Period recovery changed")

    selected = obs.loc[obs.v5_deploy | obs.v6_deploy | obs.oo.eq(1), "source_id"]
    require(len(selected) == 736, "Observed selection changed")
    controls = trials.loc[~pos, ["noise", "source_id", "flag"]].copy()
    controls["selected_in_observations"] = controls.source_id.isin(selected)
    alarm = controls.groupby(["noise", "selected_in_observations"], observed=True).agg(
        trials=("flag", "size"), hosts=("source_id", "nunique"), alarms=("flag", "sum"))
    alarm = alarm.sort_index().reset_index()
    require(alarm.alarms.sum() == 211, "Control join lost trials")

    layout = pd.read_csv(V06 / "external/layout.csv.gz", dtype={"source_id": "int64"})
    require(layout.source_id.is_unique and len(layout) == 6221, "Unexpected host list")
    sample = select_draws(layout).merge(trials, on=keys, how="left", validate="one_to_one")
    require(len(sample) == 50662 and sample.positive.eq(True).all(), "Unexpected draw selection")
    require(sample.source_id.nunique() == 5810 and sample.noise.value_counts().eq(25331).all(),
            "Unexpected noise pairing")
    sample["distance_pc_bin"] = pd.cut(sample.distance_pc, [0, 100, 200, 500, np.inf],
                                       labels=["(0,100]", "(100,200]", "(200,500]", "(500,inf)"])
    dist = sample.groupby("distance_pc_bin", observed=True).agg(
        stars=("source_id", "nunique"), trials=("flag", "size"), oo_p5=("oo_p5", "sum"),
        v5_p5=("v5_p5", "sum"), v6_p5=("v6_p5", "sum"), flags_v6=("flag", "sum")).reset_index()
    require(dist.v6_p5.tolist() == [431, 1210, 2833, 869], "Distance-stratified counts changed")
    return {"mass_period.csv": grid, "control_alarms.csv": alarm, "distance.csv": dist}


def refit_table(obs):
    # Keep all matching rows, including cases where the two versions agree.
    stars = obs[obs.v6_deploy & obs.v6_period.round(2).eq(3343.78)].copy()
    require(len(stars) == 34 and stars.region.nunique() == 11, "Observed boundary group changed")
    require(stars.grade.eq("C").all() and stars.v6_origin.eq("double").all(), "Unexpected mode")
    ratio = 2 * stars.v4_period / stars.v6_period
    require((ratio - 1.65).abs().max() < 1e-12, "Period is not on the doubled-seed boundary")
    stars["comparison"] = np.select(
        [stars.v5_vs_v6_agree, ~stars.v5_deploy], ["agree", "v6_only"], default="differ")
    require(stars.comparison.value_counts().to_dict() == {"agree": 19, "differ": 13, "v6_only": 2},
            "Version comparison changed")
    stars["order"] = stars.comparison.map({"differ": 0, "v6_only": 1, "agree": 2})
    stars = stars.sort_values(["order", "n", "source_id"], ascending=[True, False, True])
    return stars[["source_id", "region", "G", "n", "comparison", "grade", "v4_period",
                  "v5_deploy", "v5_period", "v6_period", "v6_p2", "v6_p3", "v6_origin"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write tables to a new directory instead of comparing")
    args = parser.parse_args()
    obs = pd.read_csv(V06 / "observed.csv.gz", dtype={"source_id": "int64", "region": str})
    require(obs.source_id.is_unique and len(obs) == 6244, "Unexpected observed sample")
    tables = {"refit_34.csv": refit_table(obs), **trial_tables(obs)}
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for name, table in tables.items():
        csv = table.to_csv(index=False, lineterminator="\n", float_format="%.12g")
        if args.out:
            (args.out / name).write_text(csv, encoding="utf-8")
        else:
            require(csv == (HERE / "results" / name).read_text(encoding="utf-8"), f"{name} differs")
        print(name, len(table), "rows")


if __name__ == "__main__":
    main()
