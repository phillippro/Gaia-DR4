"""Refit with selected SPHERE and Hipparcos observations held out for prediction."""
from pathlib import Path
import hashlib
import json
import tempfile
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from secular import OUT, JD, sha
from orbits import check_conversion
from gravity import arrays, initialize
from model import Model
from sample import run
from refine import train, sample
from report import reconstruct, summary
from diagnostics import elements

OPTIONS = {
    "nosp": ("SPHERE 2015 + 2016", 6500),
    "sp15": ("Hipparcos + SPHERE 2016", 7400),
    "sp16": ("Hipparcos + SPHERE 2015", 8300),
    "anchor": ("Hipparcos + SPHERE 2015 + 2016 (training)", 9200),
    "anchor2": ("Hipparcos + SPHERE 2015 + 2016", 10100),
}


def retained(case):
    return 28000 if case == "anchor2" else 14000


def setup(case="nosp"):
    rows, meta, transits = arrays("global")
    mask = (rows[:, 1] == 3) & (rows[:, 4] == 0)
    assert mask.sum() == 4
    if case not in OPTIONS:
        raise ValueError(case)
    if case in ("sp15", "sp16"):
        mask[np.flatnonzero(mask)[0:2] if case == "sp15" else np.flatnonzero(mask)[2:4]] = False
    return Model((rows[~mask], meta, transits), state_jd=JD, hip=case == "nosp")


def pilot(job):
    path, index, case = job
    model = setup(case)
    run(model, path, index, chunks=6, thin=20, initialize=initialize)


def production(job):
    path, index, case = job
    model = setup(case)
    sample(path, model, index, steps=2000 + retained(case), seed_offset=OPTIONS[case][1])
    filename = path / f"production{index}.npz"
    with np.load(filename) as a:
        p, lp, acc = a["p"][2000:], a["lp"][2000:], a["hits"] / a["counts"]
    # Preserve every 10th raw state and every score on this grid. Compute convergence
    # in the parent process from unthinned states before removing the scratch data.
    np.savez_compressed(OUT / case / filename.name, p=p[::10], lp=lp[::10], accept=acc)


def fit(workers, case):
    FOLDER = OUT / case
    FOLDER.mkdir(exist_ok=False)
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        path = Path(temp)
        jobs = [(path, i, case) for i in range(4)]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            if case == "anchor2":
                from curved import train_curved

                train_curved(path)
            else:
                list(pool.map(pilot, jobs))
                train(path)
            (FOLDER / "proposal.npz").write_bytes((path / "proposal.npz").read_bytes())
            list(pool.map(production, jobs))
        p, lp = [], []
        for i in range(4):
            with np.load(path / f"production{i}.npz") as a:
                p.append(a["p"][2000:])
                lp.append(a["lp"][2000:])
        p = np.concatenate(p, axis=1).transpose(1, 0, 2)
        lp = np.concatenate(lp, axis=1).T
        fields = elements(p, JD)
        fields.update(log_posterior=lp)
        info = {k: summary(v) for k, v in fields.items()}
        if case != "nosp":
            del info["J_Hip"]
        print(
            "unthinned",
            max(v["rhat"] for v in info.values()),
            min(v["tail"] for v in info.values()),
            flush=True,
        )
        (FOLDER / "stats.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    model = setup(case)
    p, lp = [], []
    for i in range(4):
        with np.load(FOLDER / f"production{i}.npz") as a:
            stride = retained(case) // 7000
            p.append(a["p"][::stride])
            lp.append(a["lp"][::stride])
    p = np.concatenate(p, axis=1).transpose(1, 0, 2).reshape(-1, 24)
    lp = np.concatenate(lp, axis=1).T.ravel()
    d, _ = reconstruct(
        model, p, lp, case == "nosp", np.random.default_rng(29411 + list(OPTIONS).index(case))
    )
    np.savez_compressed(FOLDER / "joint_draws.npz", **d)
    manifest = dict(
        input=model.meta,
        model_hash=hashlib.sha256(model.rows.tobytes()).hexdigest(),
        holdout=OPTIONS[case][0],
        samples=24 * retained(case),
        exported=len(p),
        checks=check_conversion(d),
        hashes={p.name: sha(p) for p in FOLDER.glob("*.npz")},
    )
    (FOLDER / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case", choices=OPTIONS, nargs="?", default="nosp")
    ap.add_argument("--workers", type=int, default=2)
    fit(**vars(ap.parse_args()))
