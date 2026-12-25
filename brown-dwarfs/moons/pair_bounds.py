"""Continuous upper bounds on the evidence for small signals in observed data.

Use the same small satellite mass at every period. These are bounds on fit
improvements in the measured series, never injection recovery or mass limits.
"""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import joint_shapes
import relative
import resolved
from catalog import table
from download import ROOT
from evidence import CEILINGS, EARTH, NEPTUNE, folded_support, support
from orbit_limit import arbitrary_signal_bound
from search import reflex, score
from survey import NOISE

MASS = {"Earth": EARTH, "Neptune": NEPTUNE, "Jupiter": 1.0}


def active(scan):
    """The orbit enters only the target rows of a joint fit.

    Retain the full residual projection, chi squared and degrees of freedom
    elsewhere. Weighted cross products require only nonzero scan vectors.
    """
    nonzero = np.hypot(scan.data.u, scan.data.v).to_numpy() > 0
    t = scan.t[nonzero]
    return SimpleNamespace(
        t=t,
        span=float(np.ptp(t)),
        data=scan.data.loc[nonzero],
        sigma=scan.sigma[nonzero],
        z=scan.z[nonzero],
    )


def bound_rows(s, host, par):
    view = active(s)
    full = view.span

    def product_gain(coef):
        d = min(s.chi, coef)
        return d * (2.0 - d / s.chi)

    for upper in (*CEILINGS, full):
        circular, _, _ = support(view, upper)
        path = None
        if upper == full:
            path, _ = folded_support(view)
        row = dict(
            max_period_d=upper,
            range="span" if path else str(int(upper)),
            visits=len(view.t),
            chi2=s.chi,
            df=s.df0,
            host_mj=host,
            parallax_mas=par,
            support_circular=circular,
            support_folded=path,
        )
        for label, mass in list(MASS.items()) + [("q01", 0.01 * host), ("q04", 0.04 * host)]:
            one = reflex(1.0, mass, host, par)
            axis = reflex(upper, mass, host, par)
            box = arbitrary_signal_bound(s, axis)
            any_e = box
            if path is not None:
                first_half = arbitrary_signal_bound(s, reflex(full / 2.0, mass, host, par))
                any_e = min(box, max(first_half, product_gain(one * path)))
            circ = min(any_e, product_gain(one * circular))
            row[label + "_any"] = float(score(any_e / s.chi, s.df0))
            row[label + "_circular"] = float(score(circ / s.chi, s.df0))
        yield row


def calculate(root, out):
    items = []
    jobs = joint_shapes.jobs_for(root, out, 1)
    for _, t, frames, options, _ in jobs:
        sid = t["source_id"]
        scan, _ = resolved.stack(frames, options, sid)
        for row in bound_rows(scan, t["host_mj"], t["parallax_mas"]):
            items.append(
                dict(
                    fit="joint",
                    source_id=sid,
                    companion_id=t["companion_id"],
                    name=t["name"],
                    formal_pair=t["formal_pair"],
                    **row
                )
            )
    for entry in relative.distinct(jobs):
        t, triple = relative.prepare(entry)
        if triple is None:
            continue
        for row in bound_rows(triple[0], t["host_mj"], t["parallax_mas"]):
            items.append(
                dict(
                    fit="relative",
                    source_id=t["source_id"],
                    companion_id=t["companion_id"],
                    name=t["name"],
                    formal_pair=t["formal_pair"],
                    **row
                )
            )
    kept = pd.DataFrame(items).sort_values(["fit", "source_id", "max_period_d"])
    kept.to_csv(out / "pair_bounds.csv", index=False, float_format="%.12g")
    print("Small-signal bounds", len(kept), flush=True)


def summarize(out):
    expanded = json.loads((out / "expanded_trials.json").read_text())
    added = json.loads((out / "additional.json").read_text())
    joint = json.loads((out / "joint_shapes.json").read_text())
    differential = json.loads((out / "relative.json").read_text())
    tables = table(out, "pair_bounds")
    earlier = pd.concat(
        [table(out, stem) for stem in ["evidence_bounds", "additional_bounds"]], ignore_index=True
    )
    earlier["range"] = [
        "span" if r.full_baseline else str(int(r.max_period_d)) for r in earlier.itertuples()
    ]
    earlier["formal_pair"] = earlier.source_id.isin(table(out, "expanded_formal").source_id)
    for tag, source in [("Earth", "earth"), ("Neptune", "neptune"), ("Jupiter", "one")]:
        earlier[tag + "_circular"] = earlier[source + "_circular_score_upper"]
        earlier[tag + "_any"] = earlier[source + "_any_e_score_upper"]
        if source != "one":
            idx = earlier.full_baseline
            earlier.loc[idx, tag + "_any"] = earlier.loc[idx, source + "_folded_score_upper"]
    rows = []
    for mode, data, scope, law1, law2 in [
        ("single", earlier, "all", added["expanded"], expanded["expanded_shapes"]),
        (
            "single",
            earlier,
            "formal",
            expanded["expanded_formal"],
            expanded["expanded_shapes_formal"],
        ),
        (
            "joint",
            tables[tables.fit == "joint"],
            "all",
            expanded["expanded_joint"],
            joint["joint_shapes"],
        ),
        (
            "joint",
            tables[tables.fit == "joint"],
            "formal",
            expanded["expanded_joint_formal"],
            joint["joint_shapes_formal"],
        ),
        (
            "relative",
            tables[tables.fit == "relative"],
            "all",
            differential["relative"],
            differential["relative_shapes"],
        ),
        (
            "relative",
            tables[tables.fit == "relative"],
            "formal",
            differential["relative_formal"],
            differential["relative_shapes_formal"],
        ),
    ]:
        selected = data if scope == "all" else data[data.formal_pair]
        for kind, control in [("circular", law1), ("any", law2)]:
            cut = max(control[k + "_union_99"] for k in NOISE)
            for limit in [str(int(k)) for k in CEILINGS] + ["span"]:
                sub = selected[selected["range"] == limit]
                if len(sub) != control["n_sources"] or sub.source_id.duplicated().any():
                    raise ValueError("Inconsistent small-signal bound coverage")
                for m in list(MASS) + ([] if mode == "single" else ["q01", "q04"]):
                    bounds = sub[m + "_" + kind]
                    ind = bounds.idxmax()
                    rows.append(
                        dict(
                            fit=mode,
                            scope=scope,
                            shape=kind,
                            range=limit,
                            mass=m,
                            n=len(sub),
                            threshold=cut,
                            below=int((bounds < cut).sum()),
                            max_bound=bounds.loc[ind],
                            source_id=sub.loc[ind, "source_id"],
                            name=sub.loc[ind, "name"],
                        )
                    )
    pd.DataFrame(rows).to_csv(out / "bound_summary.csv", index=False, float_format="%.12g")


def process(root, out):
    calculate(root, out)
    summarize(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / "observed")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    process(args.cache, args.out)
