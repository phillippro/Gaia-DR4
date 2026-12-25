"""Inject dark orbits on undetrended Gaia epoch series of covered stars without an OpenOrbit fit."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import multiprocessing as mp
from pathlib import Path
import time
import numpy as np
import pandas as pd

import direct
import native as nt
from frames import require
from real_dr4 import series
from volume import VOLUME
from volume_native import BATCH

DATA = {}


def cohort(folder=VOLUME):
    h = pd.concat([direct.frame(tag, folder) for tag in BATCH], ignore_index=True)
    r = pd.concat(
        [pd.read_parquet(folder / (tag + "_real.parquet")) for tag in BATCH], ignore_index=True
    )
    x = h.merge(
        r[["source_id", "star", "n", "visibility", "admitted", "status", "bits"]],
        on=["source_id", "star", "n"],
        validate="one_to_one",
    )
    sel = ~x.admitted & x.n.ge(13) & x.visibility.ge(12)
    require(
        len(x) == 1536 and sel.sum() == 1323 and x.loc[sel, "bits"].eq(-1).all(),
        "Changed undetected-star sample",
    )
    return x.loc[sel].sort_values("star").reset_index(drop=True)


def start(folder):
    import gaiamock as gm
    import gaiamock.dr4 as dr
    from gaiamock.dr4.catalog import c_funcs

    require(gm.__version__ == "1.1.0", "Use the pinned OpenOrbit release")
    nt.STATE.update(dr=dr, c=c_funcs())
    h = cohort(folder)
    for tag in BATCH:
        g = pd.read_csv(
            folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
        )
        a = pd.read_parquet(folder / (tag + "_epochs.parquet")).groupby("source_id")
        for s in h[h.source_id.isin(g.index)].itertuples(index=False):
            sid = int(s.source_id)
            t, psi, pf, y, sigma, transit = series(a.get_group(sid))
            require(s.n == len(t) and np.isfinite(y).all(), "Invalid intact epochs")
            DATA[s.star] = (
                s,
                g.loc[sid],
                dict(t=t, psi=psi, pf=pf, y=y, error=sigma, transit_id=transit),
            )
    require(len(DATA) == 1323, "Missing undetected-star series")


def search(s, g, a, y):
    dr = nt.STATE["dr"]
    r = dr.fit_catalog_solution(
        a["t"],
        a["psi"],
        a["pf"],
        y,
        a["error"],
        s.g,
        s.color,
        g.tentative_parallax_bias,
        source_id=int(s.source_id),
        transit_id=a["transit_id"],
        ipd_frac_multi_peak=s.ipd,
        run_jackknife="auto",
        perspective=dr.perspective_inputs(g),
    )
    require(np.isclose(s.k, r["k"], rtol=1.0e-6), "Different scale on intact epochs")
    admitted = bool(r["in_catalog"])
    require(admitted == ("flag_bits" in r), "Inconsistent warning flags")
    row = dict(
        admitted=admitted,
        status=r["status"],
        bits=int(r.get("flag_bits", -1)),
        n_clipped=int(r.get("n_clipped", 0) or 0),
        triage=bool(r["triage_pass"]),
        perspective_corrected=bool(r["perspective_corrected"]),
        solution=None,
    )
    row.update({k: r.get(k, np.nan) for k in nt.FIELDS + direct.EXTRA})
    row["fit_mj"] = nt.dark_mass(row["mass_function_msun"], s.host_msun)
    if admitted:
        require(row["period_days"] > 0 and row["fit_mj"] > 0, "Bad admission")
        v = np.r_[r["parameters"], r["covariance"][np.tril_indices(12)]]
        require(len(v) == 90, "Bad covariance")
        row["solution"] = v.astype("<f8").tobytes()
    return row


def shard(job):
    stars, block, path = job
    rows = []
    for star in stars:
        s, g, a = DATA[star]
        for geom in nt.draw_grid(int(s.source_id), "field", block):
            y = a["y"] + nt.injected(s, a, geom, "field")
            v = search(s, g, a, y)
            trial, p, m, e, _, _, _, _, w = geom
            v.update(
                star=star, block=block, trial=int(trial), area=w, true_days=p, true_mj=m, true_e=e
            )
            rows.append(v)
    z = pd.DataFrame(rows)
    direct.put(z, path)
    return len(z), int(z.admitted.sum())


def digest(folder):
    h = sha256()
    paths = [
        Path(__file__),
        Path(nt.__file__),
        Path(direct.__file__),
        nt.INPUT / "gaiamock_blobs.tsv",
    ]
    paths += [
        folder / (k + suffix)
        for k in BATCH
        for suffix in ("_real.parquet", "_source.csv.gz", "_epochs.parquet", "_hosts.tsv")
    ]
    for p in paths:
        h.update(p.read_bytes())
    return h.hexdigest()[:20]


def run(args):
    stars = cohort(args.folder).star.to_numpy()
    if args.limit:
        stars = stars[: args.limit]
    base = args.work / (digest(args.folder) + f"_{args.limit}_{args.chunk}")
    base.mkdir(parents=True, exist_ok=True)
    jobs = [
        (stars[i : i + args.chunk], b, base / f"{b}_{i:04}.parquet")
        for b in range(args.blocks)
        for i in range(0, len(stars), args.chunk)
    ]
    todo = [j for j in jobs if not j[-1].is_file()]
    print(len(stars), "intact stars", len(jobs), "shards", len(todo), "missing", flush=True)
    now = time.monotonic()
    if todo:
        with ProcessPoolExecutor(
            max_workers=args.jobs,
            mp_context=mp.get_context("spawn"),
            initializer=start,
            initargs=(args.folder,),
        ) as pool:
            n = hits = 0
            for i, f in enumerate(as_completed([pool.submit(shard, j) for j in todo]), 1):
                a, k = f.result()
                n += a
                hits += k
                if i % 10 == 0 or i == len(todo):
                    print(
                        f"{i}/{len(todo)} shards, {n} fits, {hits} admitted, {time.monotonic()-now:.1f} s",
                        flush=True,
                    )
    out = pd.concat([pd.read_parquet(job[-1]) for job in jobs], ignore_index=True)
    require(
        len(out) == len(stars) * 16 * args.blocks
        and not out.duplicated(["star", "block", "trial"]).any(),
        "Missing or repeated intact trials",
    )
    path = args.out / "intact.parquet"
    path.parent.mkdir(exist_ok=True, parents=True)
    require(args.out != VOLUME or (not args.limit and args.blocks == 3), "Partial production trial")
    direct.put(out, path)
    print("Saved", path, len(out), out.admitted.sum(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=VOLUME)
    p.add_argument("--blocks", type=int, default=3)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--chunk", type=int, default=3)
    run(p.parse_args())
