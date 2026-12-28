"""Optional export from the complete numerical study. The public replay uses run.py.

Pass the *unmodified*, verified 28 December joint project folder and an empty
output directory. Only population quadrature and aggregate power statistics
are written. Nothing in this module is needed to use the public inputs.
"""
from pathlib import Path
import argparse
import os
import sys

for env in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np


def exact(values):
    """Store single precision only when the round trip is exact."""
    values = np.asarray(values, dtype="<f8")
    single = values.astype("<f4")
    return single if np.array_equal(values, single.astype("<f8")) else values


def pack_nodes(survey, out):
    from shared import axis
    name = survey.name.lower()
    # A file of events consists of exchangeable orbital integrals, each with
    # 256 proposals. Group by integration unit without names or catalogue IDs.
    n = len(survey.keys)
    draws = 256
    np.testing.assert_array_equal(survey.owner, np.repeat(np.arange(n), draws))
    order = np.argsort(survey.event.q.reshape(n, draws).mean(axis=1), kind="stable")
    event = np.arange(n * draws).reshape(n, draws)[order].ravel()
    # The exposure integral is additive. Splitting it changes no weights.
    for role, cloud, index, limit in [
            ("events", survey.event, event, 128 * draws),
            ("selection", survey.selection, np.arange(len(survey.selection)), 25000)]:
        for j, start in enumerate(range(0, len(index), limit)):
            take = index[start:start+limit]
            raw = {k: getattr(cloud, k)[take] for k in ("p", "q", "m", "w")}
            if name == "rv":
                raw["z"] = cloud.z[take]
            if not np.array_equal(axis(raw["p"], raw["m"], raw["q"]), cloud.a[take]):
                raw["a"] = cloud.a[take]
            record = {k: exact(v) for k, v in raw.items()}
            if role == "events":
                record = {k: v.reshape(-1, draws) for k, v in record.items()}
                record["background"] = survey.bg[order[start//draws:(start+len(take))//draws]]
            filename = out / f"{name}_{role}_{j+1:02d}.npz"
            np.savez_compressed(filename, **record)
            print(filename.name, len(take), filename.stat().st_size, flush=True)


def power_inputs(out):
    """Compress the window uncertainty test to count means and linear scores."""
    from inference import main_models
    from forecast import Compressed, design, btags
    from shared import D, read, arr, rng
    from uncertainty import NBOOT, clustered, aggregate
    terms = [Compressed(x) for x in main_models(blocks=1, draws=192)]
    scenarios = [("fixed", "planet"), ("small_grains", "planet"),
                 ("grown_grains", "planet"), ("fixed", "heavy"),
                 ("fixed", "light"), ("early", "planet"),
                 ("fixed", "lowhost"), ("fixed", "jupiter")]
    output = {}
    for feat, band in scenarios:
        for ids in ([(1,)] if band == "jupiter" else [(0,), (1,), (0, 1)]):
            family = [terms[i] for i in ids]
            name = "+".join(x.t.data.name for x in family)
            h, mu, expected, obs, info = design(family, feat, band)
            if info < 1.e-7:
                continue
            shifts = []
            for c in family:
                _, eff = c.template(feat, band)
                flat = eff[c.kk]*c.w/np.sqrt(info)
                _, mc = clustered(c.t, np.zeros((2, c.t.n)), np.stack([flat, flat]))
                if c.field:
                    # Reuse the same window bootstrap for luminous near-twins.
                    weight = eff[btags(c.tw, True)]*c.contam/np.sqrt(info)
                    rows = [r for r in read(D/"schedules.csv") if r["overlap"] == "False"]
                    tags = arr(rows, "star").astype(int)
                    grouped = aggregate(c.t.data.flags["tw"]["star"], [weight], tags)
                    gen = rng("windows", 422)
                    for j in range(12):
                        part = grouped[arr(rows, "stratum") == j]
                        resample = gen.multinomial(len(part), np.full(len(part), 1./len(part)), NBOOT)-1
                        mc += resample @ part
                shifts.append(mc[:, 0])
            prefix = f"{name}__{feat}__{band}__"
            output[prefix+"bins"] = np.stack([mu, expected(1.), h/np.sqrt(info)])
            output[prefix+"windows"] = sum(shifts)
            print(name, feat, band, len(mu), flush=True)
    np.savez_compressed(out/"power.npz", **output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    root = args.study.resolve()
    if not (root/"results"/"mass_samples.npz").is_file():
        parser.error("The full numerical study with orbital draws is required for export.")
    sys.path.insert(0, str(root / "code"))
    from catalogues import gdata, rdata
    out = args.destination
    out.mkdir(exist_ok=False, parents=True)
    pack_nodes(gdata(draws=256), out)
    pack_nodes(rdata(blocks=1, draws=256), out)
    power_inputs(out)


if __name__ == "__main__":
    main()
