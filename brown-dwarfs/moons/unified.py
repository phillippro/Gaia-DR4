"""Put every eligible resolved companion on the same circular and eccentric tests.

Replay the three core comparisons and extend their trial correction to the
additional photometric systems. Also correct over just the formal Gaia pairs.
No mass-ratio controls enter these joint or single-source calibrations.
"""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import additional
import resolved
import survey_shapes
from catalog import table
from download import ROOT
from long_sensitivity import WINDOWS, correct, measured
from survey import N_NULL, NOISE


def additional_jobs(root, out, n):
    """Apply the core shared-parallax rules to the supplementary components."""
    additional.fetch(root, True)
    ledger, extra = additional.data_for(root, out, n, save=False)
    choices = ledger.set_index("source_id").choice
    inputs = []
    single = []
    joint = []
    for _, t, sample, group, _, ref_data in extra:
        if t["sample"] != "photometric":
            continue
        sid, ref = t["source_id"], t["companion_id"]
        t = dict(t, formal_pair=True, host_mj=t["mass_for_sim_mj"])
        single.append((root, t, sample, group, n))
        options = {sid: sample[1:], ref: ref_data[1:3]}
        frames = {sid: sample[0], ref: ref_data[0]}
        status = ref_data[3]
        if status in ("single", "mixed"):
            status = "test"
            if any(
                len(d) - resolved.motion(d, *options[k]).shape[1] < 8 for k, d in frames.items()
            ):
                status = "reference degrees of freedom"
        if status == "test":
            joint.append((root, t, frames, options, n))
        inputs.append(
            dict(
                source_id=sid,
                companion_id=ref,
                name=t["name"],
                formal_pair=True,
                choice=choices[sid],
                ref_choice=ref_data[3],
                target_visits=len(sample[0]),
                ref_visits=len(ref_data[0]),
                status=status,
            )
        )
    return pd.DataFrame(inputs), single, joint


def paired_jobs(jobs):
    """The only reused sky series must be in exact reciprocal pairings."""
    group = {}
    for _, t, frames, _, _ in jobs:
        pair = tuple(sorted([t["source_id"], t["companion_id"]]))
        for key in pair:
            visits = tuple(frames[key].transit_id)
            if group.setdefault(key, (pair, visits)) != (pair, visits):
                raise ValueError(f"Overlapping triples or inconsistent visits for {key}")
    return jobs


def pool(out, name, data, formal=False):
    selected = [(r, s) for r, s in data if not formal or bool(r["formal_pair"])]
    values, summary = correct(
        [r for r, _ in selected], {k: [s[k] for _, s in selected] for k in NOISE}
    )
    if values[values.winner].source_id.duplicated().any():
        raise ValueError(f"Tied windows in {name}")
    if "companion_id" in values:
        summary["pairs"] = len(
            {tuple(sorted([r["source_id"], r["companion_id"]])) for r, _ in selected}
        )
    values.to_csv(out / (name + ".csv"), index=False, float_format="%.10g")
    return summary


def shared_parallax(root, out, inputs, extra, n):
    audit, jobs = resolved.load_jobs(root, out, n)
    fields = list(inputs.columns)
    ledger = pd.concat(
        [audit[fields].assign(cohort="core"), inputs.assign(cohort="supplement")], ignore_index=True
    )
    ledger.to_csv(out / "expanded_joint_inputs.csv", index=False)
    rows = []
    for job in paired_jobs(jobs + extra):
        profiles, sims = resolved.measured(job)
        for j, p in enumerate(profiles):
            rows.append((p, {k: sims[k][j] for k in NOISE}))
    return rows


def single_series(root, out, core, other):
    expected = table(out, "expanded").set_index(["source_id", "window"])
    circular, shapes, extra_grid = [], [], []
    for job in sorted(core + other, key=lambda job: job[1]["source_id"]):
        _, t, sample, group, n = job
        results = survey_shapes.trial(job)
        for (forms, maxima), window in zip(results, WINDOWS):
            first = forms[0]
            old = expected.loc[(t["source_id"], window)]
            np.testing.assert_allclose(
                [first[k] for k in ("score", "axis_mas", "grid_day")],
                [old.score, old.axis_mas, old.grid_day],
                rtol=1.0e-7,
            )
            if t["tier"] == "photometric":
                extra_grid.extend(forms)
            shapes.append((max(forms, key=lambda r: r["score"]), maxima))
            if t["formal_pair"]:
                r, sims = measured(root, SimpleNamespace(**t), sample, group, window, n)
                r["formal_pair"] = True
                np.testing.assert_allclose(r["score"], first["score"], rtol=1.0e-7)
                for k in NOISE:
                    if np.any(sims[k] > maxima[k] + 1.0e-8):
                        raise ValueError("Circular template absent from eccentric search")
                circular.append((r, sims))
    pd.DataFrame(extra_grid).to_csv(
        out / "additional_shape_grid.csv", index=False, float_format="%.10g"
    )
    return circular, shapes


def process(root, out, meta, samples, shared, offline, n):
    if not offline:
        additional.fetch(root, False)
    inputs, other, pair_extra = additional_jobs(root, out, n)
    core = survey_shapes.jobs_for(root, out, meta, samples, shared, offline, n)
    circ, ecc = single_series(root, out, core, other)
    report = {"expanded_formal": pool(out, "expanded_formal", circ)}
    report["expanded_shapes"] = pool(out, "expanded_shapes", ecc)
    report["expanded_shapes_formal"] = pool(out, "expanded_shapes_formal", ecc, True)
    del circ, ecc
    joint = shared_parallax(root, out, inputs, pair_extra, n)
    report["expanded_joint"] = pool(out, "expanded_joint", joint)
    report["expanded_joint_formal"] = pool(out, "expanded_joint_formal", joint, True)
    (out / "expanded_trials.json").write_text(json.dumps(report, indent=2) + "\n")


def prepare_extra(root, out, n):
    """Optional restart point to cache only the new sources before pooling."""
    _, one, two = additional_jobs(root, out, n)
    paired_jobs(two)
    print("Additional single and joint", len(one), len(two), flush=True)
    for job in one:
        survey_shapes.trial(job)
    for job in two:
        resolved.measured(job)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    args = p.parse_args()
    prepare_extra(args.cache, args.out, N_NULL)
