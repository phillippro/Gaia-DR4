"""How does reclassifying orbits change a fixed-list difference of means?

Condition on the eight original inner eccentricities. Draw one realization per
refitted orbit with a single shared stellar mass for both its mass and axis.
Describe changes among these named objects only. There is no survey weighting.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from five_model import ADDED, HD, HOST, INPUT, OUT, NIGHTLY, derive, data
from assess import published
from forecast_rv import get_draws
from posterior import quant, write

TARGETS = HD + ADDED
RULES = ("original_only", "possible_additions", "central_host", "draw_host", "all_seven_hosts")


def classify(mass, axis):
    heavy = (mass >= 10.0) & (mass < 20.0)
    inner = heavy & (axis >= 2.0) & (axis < 5.0)
    outer = heavy & (axis >= 5.0) & (axis < 20.0)
    return inner, outer


def simulate(folder, out, n=131072, night=False):
    suffix = "_nightly" if night else ""
    inner, old = published()
    unchanged = inner.e.to_numpy()
    entries = data("entry_stars").set_index("hd")
    check = pd.read_table(out / "handley_matches.tsv")
    cases = []
    fits = []
    for hd in TARGETS:
        tag = "gaps" if hd == 72659 else "joint"
        if night and hd in NIGHTLY:
            tag = "nightly"
        post = np.vstack(get_draws(folder, tag, hd))
        rng = np.random.default_rng([2026122427, hd])
        p = post[rng.integers(len(post), size=n)]
        host = rng.normal(*HOST[hd], n)
        q = derive(p, host)
        i, o = classify(q["mj"], q["au"])
        new = hd in ADDED
        if new:
            r = entries.loc[hd]
            np.testing.assert_allclose(HOST[hd], [r.mass_c, r.mass_err_c], rtol=1.0e-7)
            if r.logg_c <= 3.9:
                raise ValueError("Evolved entrant")
        ok = (host >= 0.6) & (host <= 1.4)
        central = 0.6 <= HOST[hd][0] <= 1.4
        cases.append((p[:, 1], i, o, ok, central))
        b = old.loc[hd]
        h = check.loc[check.orbit == b.orbit]
        row = dict(
            hd=hd,
            mode=tag,
            new=int(new),
            n=n,
            published_mj=b.mass,
            published_au=b.au,
            published_e=b.e,
            host=HOST[hd][0],
            host_err=HOST[hd][1],
            host_central=int(central),
            host_allowed=ok.mean(),
            inner=i.mean(),
            outer=o.mean(),
            both_inner=(i & ok).mean(),
            both_outer=(o & ok).mean(),
        )
        for field in ("mj", "au", "e"):
            row["handley_" + field] = h["new_" + field].iloc[0] if len(h) else np.nan
        for key, values in (("mj", q["mj"]), ("au", q["au"]), ("e", p[:, 1])):
            for u, val in quant(values).items():
                row[key + "_" + u] = val
        fits.append(row)
    write(fits, "assigned" + suffix, out)
    e, inc, exc, star, point = map(np.asarray, zip(*cases))
    added = np.isin(TARGETS, ADDED)[:, None]
    use = {
        "original_only": ~added,
        "possible_additions": np.ones_like(added),
        "central_host": ~added | point[:, None],
        "draw_host": ~added | star,
        "all_seven_hosts": star,
    }
    results = []
    counts = []
    for name in RULES:
        allowed = use[name]
        for omit in [0] + list(TARGETS) + [int(s) for s in inner.hd]:
            mask = allowed & (np.array(TARGETS)[:, None] != omit)
            base = unchanged[inner.hd.to_numpy() != omit]
            take_i = inc & mask
            take_o = exc & mask
            ni = len(base) + take_i.sum(axis=0)
            no = take_o.sum(axis=0)
            valid = no > 0
            ei = (base.sum() + (take_i * e).sum(axis=0)) / ni
            eo = (take_o * e).sum(axis=0)[valid] / no[valid]
            diff = ei[valid] - eo
            results.append(
                dict(
                    rule=name,
                    omit=omit,
                    n=n,
                    used=valid.sum(),
                    mean_i=ni.mean(),
                    mean_o=no.mean(),
                    both_inner_mean=ei[valid].mean(),
                    both_outer_mean=eo.mean(),
                    mean_diff=diff.mean(),
                    positive=(diff > 0.0).mean(),
                    **quant(diff)
                )
            )
            if omit == 0:
                code = ni * 16 + no
                vals, freq = np.unique(code, return_counts=True)
                counts.extend(
                    dict(rule=name, n_inner=v // 16, n_outer=v % 16, draws=k, fraction=k / n)
                    for v, k in zip(vals, freq)
                )
                print(
                    name,
                    round(ni.mean(), 3),
                    round(no.mean(), 3),
                    round(diff.mean(), 4),
                    np.round(np.quantile(diff, [0.025, 0.5, 0.975]), 4),
                    flush=True,
                )
    write(results, "migration" + suffix, out)
    write(counts, "migration_counts" + suffix, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    args = p.parse_args()
    for overnight in (False, True):
        simulate(**vars(args), night=overnight)
