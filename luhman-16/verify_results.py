"""Check the published Luhman 16 tables, optionally against a local full replay."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

REFERENCE = Path(__file__).resolve().parent / "results"


def verify(folder=REFERENCE, replay=False):
    summary = json.loads((folder / "summary.json").read_text())
    if replay:
        ref = json.loads((REFERENCE / "summary.json").read_text())
        for key in ("seed", "target_days", "draws_per_cell", "null_draws"):
            if summary[key] != ref[key]:
                raise ValueError(f"Different {key}. Use the settings in RESULTS.md.")

    def read(name):
        table = pd.read_csv(folder / name)
        if replay:
            pd.testing.assert_frame_equal(table, pd.read_csv(REFERENCE / name),
                                          check_exact=False, rtol=1e-4, atol=1e-4)
        return table

    n = summary["draws_per_cell"]
    for dataset in ("gaia", "joint"):
        fit = summary["fits"][dataset]
        periods = read(dataset + "_periods.csv")
        blind = periods[periods.blind]
        if not periods.period_d.is_unique or not blind.period_d.between(10, 400).all():
            raise ValueError(f"Invalid period grid for {dataset}")
        observed = blind[["gain_A", "gain_B"]].to_numpy()
        i, k = np.unravel_index(observed.argmax(), observed.shape)
        peak, host = blind.iloc[i].period_d, "AB"[k]
        for suffix in ("", "_gaussian"):
            name = dataset + suffix
            search = fit["search" + suffix]
            if search["host"] != host:
                raise ValueError(f"Peak host mismatch for {name}")
            np.testing.assert_allclose([peak, observed[i, k]], [search["period_d"], search["gain"]])
            grid = read(name + "_recovery.csv")
            keys = ["host", "period_d", "mass_mj"]
            expected = pd.MultiIndex.from_product(
                [["A", "B"], [100., summary["target_days"], 300.], [.054, .179275, .3, .5, 1.]],
                names=keys)
            pd.testing.assert_index_equal(grid.set_index(keys).index.sort_values(), expected)
            counts = grid[["recovered", "wrong_host", "alias"]]
            if (counts < 0).any().any() or (counts.sum(axis=1) > n).any() or (grid.trials != n).any():
                raise ValueError(f"Inconsistent trial counts for {name}")
            np.testing.assert_allclose(grid.fraction, grid.recovered / n)
            if replay:
                maxima = pd.read_csv(folder / f"{name}_null.csv").gain
                if len(maxima) != summary["null_draws"]:
                    raise ValueError(f"Missing null draws for {name}")
                np.testing.assert_allclose(
                    [np.quantile(maxima, .99, method="higher"),
                     (1 + (maxima >= search["gain"]).sum()) / (1 + len(maxima))],
                    [search["threshold_99"], search["global_tail"]])
                draws = pd.read_csv(folder / f"{name}_injections.csv")
                grouped = draws.groupby(["injected_host", "injected_period", "mass_mj"])
                groups = grid.set_index(keys).sort_index()
                np.testing.assert_array_equal(grouped.size().to_numpy(), groups.trials.to_numpy())
                np.testing.assert_array_equal(grouped.recovered.sum().to_numpy(), groups.recovered.to_numpy())
    np.testing.assert_array_equal(read("seasons.csv").omitted, np.arange(2014, 2021))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, help="Also compare a full local replay with the published tables")
    args = parser.parse_args()
    verify()
    if args.run:
        verify(args.run, replay=True)
    print("PASS: reference tables" + (" and local replay" if args.run else ""))
