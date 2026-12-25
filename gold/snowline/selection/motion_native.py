"""Repeat a fixed block with proper motion restored. Recoveries use the unmodified native fitter."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import multiprocessing as mp
from pathlib import Path
import time

import direct
import native as nt
import numpy as np
import pandas as pd

from dr4_epochs import DIRECT
from frames import require
from volume import VOLUME
from volume_native import BATCH, covered_frames


def start(profile, path):
    if profile == "field":
        direct.TAGS[profile] = BATCH
    direct.start(profile, path)


def nuisance(a):
    t, psi, pf, y, err = [a[k] for k in ("t", "psi", "pf", "y", "sigma")]
    s, c = np.sin(psi), np.cos(psi)
    A = np.column_stack([s, c, pf, t * s, t * c])
    p, _, rank, _ = np.linalg.lstsq(A / err[:, None], y / err, rcond=1.0e-10)
    if rank < 5:
        # Such a schedule cannot estimate both components of the motion.
        p = np.zeros(5)
    return p, rank, t * (p[3] * s + p[4] * c)


def host(profile, index):
    st, a, g, fit = direct.data(index)
    geometry = nt.draw_grid(st.source_id, profile, 0)
    q, rank, shift = nuisance(a)
    bias = nt.STATE["dr"].fill_parallax_bias(g["tentative_parallax_bias"], st.g, st.color)[0]
    baseline = (1000.0 / st.distance_pc + bias) * a["pf"]
    # Identical times, angles, orbits, measurement errors, random streams and clip policy.
    # One injected trial per original 5-20 MJ period stratum for each noise model.
    for noise, samples in direct.noises(st, a, g, fit, profile, 0, len(geometry)):
        for geom, z in zip(geometry[: nt.K], samples[: nt.K]):
            trial, p, m, e, *_ = geom
            y = (baseline + z) + nt.injected(st, a, geom, profile)
            result = direct.solve(st, a, g, y + shift)
            yield dict(
                **result,
                star=int(index),
                block=0,
                trial=int(trial),
                noise=noise,
                true_days=p,
                true_mj=m,
                true_e=e,
                pmra=q[3],
                pmdec=q[4],
                rank=rank,
                max_change=np.max(abs(shift)),
            )


def part(job):
    profile, ids, path = job
    rows = pd.DataFrame([r for k in ids for r in host(profile, k)])
    require(len(rows) == len(ids) * nt.K * 2, "Truncated trial set")
    direct.put(rows, path)
    return len(rows)


def run(work, profile, jobs, limit, chunk):
    path = DIRECT
    if profile == "field":
        path = work / "covered"
        direct.TAGS[profile] = BATCH
        covered_frames(VOLUME, path)
    key = sha256(Path(__file__).read_bytes() + direct.digest(profile, path).encode()).hexdigest()[
        :12
    ]
    save = work / (profile + "_" + key + f"_{chunk}_{limit}")
    save.mkdir(parents=True, exist_ok=True)
    ids = np.sort(
        np.concatenate([direct.frame(tag, path).star.values for tag in direct.TAGS[profile]])
    )
    require(len(ids) == (461 if profile == "target" else 1471), "Unexpected coverage")
    if limit:
        ids = ids[:limit]
    tasks = [
        (profile, ids[j : j + chunk], save / f"job_{j:04d}.parquet")
        for j in range(0, len(ids), chunk)
    ]
    todo = [x for x in tasks if not x[-1].exists()]
    print(profile, len(tasks), "shards", len(todo), "left", flush=True)
    begin = time.monotonic()
    if todo:
        with ProcessPoolExecutor(
            max_workers=jobs,
            mp_context=mp.get_context("spawn"),
            initializer=start,
            initargs=(profile, path),
        ) as pool:
            pending = [pool.submit(part, item) for item in todo]
            k = 0
            for i, f in enumerate(as_completed(pending), 1):
                k += f.result()
                if i == 1 or i % 10 == 0 or i == len(todo):
                    print(
                        f"{i}/{len(todo)} shards, {k} fits, {profile}, {time.monotonic()-begin:.1f} s",
                        flush=True,
                    )
    d = pd.concat(
        [pd.read_parquet(task[-1], use_threads=False) for task in tasks], ignore_index=True
    )
    keys = ["star", "noise", "trial"]
    require(
        not d.duplicated(keys).any() and d.groupby("star").size().eq(nt.K * 2).all(),
        "Duplicate motion fit",
    )
    require(
        d.star.nunique() == len(ids) and d.admitted.equals(d.solution.notna()), "Bad fit storage"
    )
    if not limit:
        direct.put(
            d.sort_values(keys), (DIRECT if profile == "target" else VOLUME) / "motion.parquet"
        )
    print(profile, len(d), "fits", d.admitted.sum(), "admissions", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", required=True, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--chunk", type=int, default=6)
    p.add_argument("--profile", choices=["target", "field", "both"], default="both")
    args = p.parse_args()
    for name in ["target", "field"] if args.profile == "both" else [args.profile]:
        run(args.work, name, args.jobs, args.limit, args.chunk)
