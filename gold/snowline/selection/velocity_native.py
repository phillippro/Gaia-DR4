"""Recover line-of-sight coordinates of the exact DR4 astrometric draws, blind to all RVs."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import numpy as np
import pandas as pd

from audit import INPUT, require
from baseline_inputs import SETS
from native import unpack
from orbit_integrals import (
    stars,
    output_name,
    linear_setup,
    check_solution,
    one_estimate,
    PARTS,
    OUTPUT_DRAWS,
    SUMMARY,
)
from refine_orbits import EXTRA
from real_dr4 import series, corrected

VELOCITY = INPUT / "velocity"


def posteriors(case):
    root = output_name(INPUT)
    with np.load(root / (case + ".npz"), allow_pickle=False) as q:
        sid = q["source_id"]
        mass = q["host"]
        raw = q["draws"]
        meta = q["metrics"]
        np.testing.assert_array_equal(q["fields"], np.array(SUMMARY))
    with np.load(root / "refinement.npz", allow_pickle=False) as f:
        use = f["design"] == case
        j = pd.Index(sid).get_indexer(f["source_id"][use])
        require((j >= 0).all() and len(np.unique(j)) == len(j), "Missing refined orbits")
        np.testing.assert_array_equal(mass[j], f["host"][use])
        raw[j] = f["draws"][use]
        meta[j] = f["metrics"][use]
    return sid, mass, raw, meta


def repeat(sid, g, fit, t, hosts, n):
    import gaiamock.dr4 as dr

    require(n in (8192, EXTRA), "Unknown number of proposals")
    offset = 12 if n == EXTRA else 0
    th, _ = unpack(fit.solution)
    a = series(t)
    a[3] = corrected(g, a, fit.perspective_corrected)
    a[4] = a[4] * fit.k
    keep = np.unpackbits(np.frombuffer(fit.keep, dtype=np.uint8), count=len(t)).astype(bool)
    columns = a[:5] + ([dr.field_template(a[0], a[5], g.bp_rp)] if fit.template else [])
    arr = [np.ascontiguousarray(k[keep], dtype=np.float64) for k in columns]
    base = linear_setup(arr)
    check_solution(base, th, fit)
    out = []
    for rep in range(PARTS):
        aux = []
        values, meta = one_estimate(sid, offset + rep, base, arr, fit, th, hosts, n, collect=aux)
        out.append((values, meta, np.stack(aux)))
    return tuple(np.stack(z, axis=1) for z in zip(*out))


def run(work, folder, limit):
    import gaiamock as gm

    require(gm.__version__ == "1.1.0", "Use the pinned solver")
    reference = {k: posteriors(k) for k in ("target", "survey")}
    index = {k: pd.Index(v[0]) for k, v in reference.items()}
    extra = {k: np.zeros_like(r[2]) for k, r in reference.items()}
    flag = {k: np.zeros(len(r[0]), bool) for k, r in reference.items()}
    people = stars()
    total = 0
    digest = sha256()
    for path in (
        Path(__file__),
        Path(__file__).with_name("orbit_integrals.py"),
        INPUT / "gaiamock_blobs.tsv",
    ):
        digest.update(path.read_bytes())
    for root, name in SETS:
        paths = [root / (name + s) for s in ("_real.parquet", "_source.csv.gz", "_epochs.parquet")]
        for p in paths:
            digest.update(p.read_bytes())
        fitted = pd.read_parquet(paths[0]).set_index("source_id")
        source = pd.read_csv(paths[1], index_col="source_id", float_precision="round_trip")
        ep = pd.read_parquet(paths[2]).groupby("source_id")
        for sid in people.index.intersection(fitted.index):
            host = people.loc[sid].dropna()
            indices = {key: index[key].get_loc(sid) for key in host.index}
            n = {int(reference[key][3][i, 0, 0]) for key, i in indices.items()}
            require(len(n) == 1, "Two proposal counts")
            trials = n.pop()
            file = work / (digest.hexdigest()[:10] + "_" + str(sid) + "_" + str(trials) + ".npz")
            file.parent.mkdir(parents=True, exist_ok=True)
            token = sha256()
            for key, i in indices.items():
                token.update(reference[key][2][i].tobytes())
            if not file.is_file():
                values, stats, v = repeat(
                    sid, source.loc[sid], fitted.loc[sid], ep.get_group(sid), host.values, trials
                )
                for j, (key, i) in enumerate(indices.items()):
                    np.testing.assert_array_equal(values[j], reference[key][2][i])
                    np.testing.assert_allclose(
                        stats[j], reference[key][3][i], rtol=1.0e-10, atol=1.0e-10
                    )
                temp = file.with_suffix(".part.npz")
                np.savez_compressed(temp, token=token.hexdigest(), side=v)
                os.replace(temp, file)
            with np.load(file, allow_pickle=False) as z:
                require(z["token"].item() == token.hexdigest(), "Changed archived draws")
                v = z["side"]
                for j, (key, i) in enumerate(indices.items()):
                    require(not flag[key][i] and np.isfinite(v[j]).all(), "Bad matched orbit")
                    extra[key][i] = v[j]
                    flag[key][i] = True
            total += 1
            if total <= 3 or total % 20 == 0:
                print(total, "of 609", sid, trials, "proposals per run", flush=True)
            if limit and total >= limit:
                return
    require(total == 609 and all(x.all() for x in flag.values()), "Missing Doppler projections")
    folder.mkdir(parents=True, exist_ok=True)
    for key, z in extra.items():
        np.savez_compressed(
            folder / (key + ".npz"),
            source_id=reference[key][0],
            side=z,
            fields=np.array(["phase", "C_au", "H_au"]),
        )
    print(
        "Verified all",
        sum(map(len, flag.values())) * PARTS * OUTPUT_DRAWS,
        "matched period, mass and eccentricity draws",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=VELOCITY)
    p.add_argument("--limit", type=int, default=0)
    a = p.parse_args()
    run(a.work, a.folder, a.limit)
