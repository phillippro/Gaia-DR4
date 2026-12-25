"""Spend extra numerical effort on unstable integrations. Never remove a source from the fit."""
import argparse
import os
from pathlib import Path
import numpy as np
import pandas as pd

from audit import INPUT, require
from dr4_epochs import DIRECT
from native import unpack
from orbit_integrals import (
    SUMMARY,
    PARTS,
    output_name,
    stars,
    linear_setup,
    check_solution,
    one_estimate,
)
from real_dr4 import series, corrected
from volume import VOLUME

EXTRA = 65536
CASES = ("target", "survey")


def flagged(q):
    t = {k: q[:, :, i] for i, k in enumerate(SUMMARY)}
    low = np.minimum(t["dark_ess"], t["twin_ess"]).min(1) < 300.0
    high = np.maximum(t["dark_max"], t["twin_max"]).max(1) > 0.05
    contrast = t["twin_log"] - t["dark_log"]
    shift = np.abs(contrast[:, 0] - contrast[:, 1]) > 0.1
    return low | high | shift


def needed(folder=INPUT):
    ids = []
    for case in CASES:
        with np.load(output_name(folder) / (case + ".npz"), allow_pickle=False) as f:
            ids.extend(f["source_id"][flagged(f["metrics"])].tolist())
    return np.unique(np.asarray(ids, dtype=np.int64))


def recompute(sid, hosts, a, g, fit):
    import gaiamock.dr4 as dr

    th, _ = unpack(fit.solution)
    arr = series(a)
    arr[3] = corrected(g, arr, fit.perspective_corrected)
    arr[4] = arr[4] * fit.k
    good = np.unpackbits(np.frombuffer(fit.keep, dtype=np.uint8), count=len(a)).astype(bool)
    cols = arr[:5] + ([dr.field_template(arr[0], arr[5], g.bp_rp)] if fit.template else [])
    data = [np.ascontiguousarray(x[good], dtype=np.float64) for x in cols]
    base = linear_setup(data)
    check_solution(base, th, fit)
    out = [one_estimate(sid, 12 + i, base, data, fit, th, hosts, EXTRA) for i in range(PARTS)]
    return {k: np.stack([v[j] for v in out], axis=1) for j, k in enumerate(("draws", "metrics"))}


def run(folder):
    todo = needed(folder)
    print("Integrations to refine", len(todo), flush=True)
    h = stars().loc[todo]
    results = []
    for tag in ("target", "edge", "wide", "surveyextra"):
        root = VOLUME if tag == "surveyextra" else DIRECT
        f = pd.read_parquet(root / (tag + "_real.parquet")).set_index("source_id")
        use = h.index.intersection(f.index)
        if len(use) == 0:
            continue
        ep = pd.read_parquet(root / (tag + "_epochs.parquet")).groupby("source_id")
        gs = pd.read_csv(
            root / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
        )
        for sid in use:
            host = h.loc[sid].dropna()
            z = recompute(int(sid), host.values, ep.get_group(sid), gs.loc[sid], f.loc[sid])
            for j, case in enumerate(host.index):
                results.append((case, sid, host.iloc[j], z["draws"][j], z["metrics"][j]))
            print(sid, "updated minimum ESS", round(z["metrics"][:, :, 5:7].min()), flush=True)
        h = h.drop(use)
    require(not len(h) and len(results) > 0, "Unexpected refinement cohort")
    keys = ("design", "source_id", "host", "draws", "metrics")
    path = output_name(folder) / "refinement.npz"
    tmp = path.with_suffix(".part.npz")
    np.savez_compressed(tmp, **{k: np.stack(a) for k, a in zip(keys, zip(*results))})
    os.replace(tmp, path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT)
    run(p.parse_args().folder)
