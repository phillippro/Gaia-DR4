"""Profile two ambiguous fits on the same transit weights. Diagnostic only."""

import argparse
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.optimize import minimize_scalar

import astrometry as a
import dr4_mirror as mirror
from orbit_catalog import PILOT, match

IDS = [4655675936766730624, 4656012937078289280]


def profile(table):
    cfg = a.settings({})
    s = a.collapse(table, cfg)
    result = a.analyze(s, cfg)
    w = a.robust(s, cfg)[2]
    fit = result["orbit"]
    cat = match(json.loads(PILOT.read_text()), s.sid)

    def profile_point(period, e):
        def solution(phase):
            design = np.column_stack((s.design(), a.orbit_design(s, period, e, phase)))
            return a.solve(design, s.y, w)

        def chi(phase):
            return solution(phase)[2]

        grid = np.linspace(0, 2 * np.pi, 128, endpoint=False)
        vals = np.array([chi(u) for u in grid])
        step = 2 * np.pi / len(grid)
        trials = [
            minimize_scalar(chi, method="bounded", bounds=(u - step, u + step))
            for u in grid[(vals <= np.roll(vals, 1)) & (vals <= np.roll(vals, -1))]
        ]
        opt = min(trials, key=lambda v: v.fun)
        beta, res, c2, _ = solution(opt.x)
        elem = a.elements(beta[5:])
        return dict(
            fixed_period=period,
            fixed_e=e,
            delta_chi2=c2 - fit["chi2"],
            a_mas=elem["a_mas"],
            i_deg=elem["i_deg"],
            wrms=a.wrms(res, w),
        )

    out = dict(
        free={
            k: fit[k]
            for k in ("period_d", "ecc", "a_mas", "i_deg", "chi2", "delta_bic")
        },
        n=result["used"],
        down=result["down"],
    )
    for key in ("nss", "oo"):
        ref = cat[key]
        if ref:
            out[key] = profile_point(ref["period_d"], ref["ecc"])
    out["same_period_nss_e"] = profile_point(fit["period_d"], cat["nss"]["ecc"])
    local = a.run(table, seed=cat["nss"]["period_d"])["orbit"]
    if local:
        out["nss_seed"] = dict(
            period_d=local["period_d"],
            ecc=local["ecc"],
            delta_chi2=local["chi2"] - fit["chi2"],
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--root", type=Path)
    group.add_argument("--epochs", type=Path)
    opts = p.parse_args()

    def get(i):
        if opts.epochs:
            return pq.read_table(
                opts.epochs, columns=a.COLS, filters=[("source_id", "=", i)]
            )
        return mirror.lookup(opts.root, [i], columns=a.COLS)

    print(json.dumps({str(i): profile(get(i)) for i in IDS}, allow_nan=False, indent=2))
