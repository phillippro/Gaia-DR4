"""Condition on period totals separately within 100 pc and from 100 to 200 pc.

No contribution from the absolute abundance or the pooled period peak is
available to distinguish the models in this check.
"""
import argparse
import ctypes
from pathlib import Path

import numpy as np

import compatibility
import conditional
from audit import OUTPUT, write, require
from volume import VOLUME
from volume_catalogue import observed, sample_frame
from volume_power import period_counts, strata, trials


def compare(obs, x, dest, rep, lib):
    y = period_counts(obs, True)
    require(y.shape == (6, 9) and np.all(y.sum(1) > 0), "Empty distance or mass stratum")
    write([conditional.independence(y)], "volume_independence", dest)
    tables = {}
    for i, noise in enumerate(("synthetic", "residual")):
        tag = "survey_distance" + ("_residual" if i else "")
        d = x.loc[x.selected & x.noise.eq(noise)].copy()
        d["stratum"] = strata(d, True)
        shared = conditional.prepare(d, y, lib, "block", "standard", 10 + i)
        tab = conditional.experiment(tag, d, y, rep, lib, shared)
        detail, tests = compatibility.test(tag, d, y, rep, lib, shared)
        # The no-peak restriction is exactly the global feature comparison.
        zero = tests[0]
        ref = tab["conditional_adequacy"][0]
        np.testing.assert_allclose(
            [zero["observed"], zero["critical"]],
            [ref["feature"], ref["feature_cut"]],
            rtol=1.0e-8,
            atol=1.0e-8,
        )
        tab.update(compatibility_detail=detail, compatibility=tests)
        for name, rows in tab.items():
            tables.setdefault(name, []).extend(rows)
    for name, rows in tables.items():
        write(rows, "volume_" + name, dest)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--rep", type=int, default=4096)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--lib", type=Path)
    args = p.parse_args()
    lib = ctypes.CDLL(str(args.lib.resolve())) if args.lib else None
    compare(observed(sample_frame(args.folder)[0]), trials(args.folder), args.out, args.rep, lib)


if __name__ == "__main__":
    main()
