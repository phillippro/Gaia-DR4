"""Hide each HipDR4 star's schedule and compare paired injections on a nearby star.

Use the same real host properties and the first synthetic block on both sides.
The validation also replaces individual errors by a typical error at G and colour,
and omits IPD. It is a check on the combined approximation, not on time sampling alone.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import multiprocessing as mp
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import native
from audit import INPUT, OUTPUT, GROUPS, frame, checked, calibration, band, write
from frames import angular, sky, unit, verify_sources, require

DATA = ("t", "psi", "pf", "transit_id", "sigma")


def prepare(source, dest):
    import gaiamock.dr4 as dr

    verify_sources(source)
    hd = source / "rv-accelerations/HipDR4"
    h = frame()
    h = h[h.design.eq("hip")].sort_values("star").copy()
    base = pd.read_csv(hd / "parent.csv", index_col="source_id")
    phot = pd.read_csv(hd / "phot/hosts.csv", index_col="source_id")
    other = base[~base.index.isin(h.source_id)].sort_index()
    # The donor's transit times, angles and parallax factors stay together.
    tree = cKDTree(unit(other.ra, other.dec))
    sep, ix = tree.query(sky(h.source_id))
    h["donor_id"] = other.index.to_numpy()[ix]
    h["separation_deg"] = angular(sep)
    require(not h.source_id.isin(h.donor_id).any(), "Own or validation schedule included")
    bright = phot[
        phot.phot_g_mean_mag.lt(6.5) & phot.bp_rp.notna() & phot.index.isin(other.index)
    ].copy()
    want = set(h.donor_id) | set(bright.index)
    parts = []
    for f in sorted((hd / "al").glob("*.parquet")):
        z = pd.read_parquet(f, columns=["source_id", "sig", *DATA[:-1]])
        parts.append(z[z.source_id.isin(want)])
    a = pd.concat(parts).sort_values(["source_id", "t", "transit_id"])
    bright["smed"] = a.groupby("source_id").sig.median().reindex(bright.index)
    epochs = dict(list(a.groupby("source_id")))
    sig = np.asarray(dr.formal_epoch_error(h.g.to_numpy(), h.color.to_numpy())) * h.k.to_numpy()
    bright_fallback = ~np.isfinite(sig)
    for j in np.flatnonzero(bright_fallback):
        s = h.iloc[j]
        require(s.g < 6.5, "Unexpectedly missing formal uncertainties")
        close = (
            (bright.phot_g_mean_mag - s.g) ** 2 + 0.25 * (bright.bp_rp - s.color) ** 2
        ).nsmallest(10)
        sig[j] = bright.loc[close.index, "smed"].median()
    require(np.all(sig > 0), "Missing proxy errors")
    h["bright_fallback"] = bright_fallback
    h["median_sigma_mas"] = sig
    h["n"] = [len(epochs[sid]) for sid in h.donor_id]
    require(h.n.min() >= 13 and np.array_equal(h.star, np.arange(len(h))), "Missing schedules")
    h["ipd"] = np.nan
    offsets = np.r_[0, np.cumsum(h.n)]
    data = {
        col: np.concatenate([epochs[sid][col].to_numpy() for sid in h.donor_id])
        for col in DATA[:-1]
    }
    data["sigma"] = np.repeat(sig, h.n.to_numpy())
    dest.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dest / "nearby.npz", offsets=offsets, **data)
    h.to_csv(dest / "nearby.tsv", sep="\t", index=False)
    print(
        "Validation donors",
        h.donor_id.nunique(),
        "median separation",
        h.separation_deg.median(),
        "median n",
        h.n.median(),
        "bright fallback",
        bright_fallback.sum(),
        flush=True,
    )


def sample(folder):
    return pd.read_csv(folder / "nearby.tsv", sep="\t", float_precision="round_trip")


def init(folder):
    native.start()
    with np.load(folder / "nearby.npz", allow_pickle=False) as arrays:
        native.STATE["a"] = dict(arrays)
    native.STATE["hosts"] = list(sample(folder).itertuples(index=False))


def paired(star):
    s, a = native.data(star)
    grid = native.draw_grid(s.source_id, "hip", 0)
    noise, eps = next(native.block_noise(s, a, "hip", 0, len(grid)))
    require(noise == "synthetic", "Control ordering changed")
    records = []
    for g, u in zip(grid, eps):
        idx, p, m, e, _, _, _, _, w = g
        signal = native.injected(s, a, g, "hip")
        y = 1000.0 / s.distance_pc * a["pf"] + u
        for present, x in [(False, y), (True, y + signal)]:
            result = native.solve(s, a, x, detailed=True)
            records.append(
                dict(
                    star=star,
                    block=0,
                    trial=int(idx),
                    noise=noise,
                    injected=present,
                    true_days=p if present else np.nan,
                    true_mj=m if present else np.nan,
                    true_e=e if present else np.nan,
                    area=w,
                    **result,
                )
            )
    return records


def part(indices, file):
    rows = [x for j in indices for x in paired(j)]
    a = pd.DataFrame(rows)
    tmp = file.with_suffix(".tmp")
    a.to_parquet(tmp, index=False, compression="zstd")
    os.replace(tmp, file)
    return len(a), int(a.admitted.sum())


def refit(folder, work, jobs, limit):
    if limit and folder.resolve() == INPUT.resolve():
        raise ValueError("Use a separate input/output folder for a smoke test")
    work.mkdir(parents=True, exist_ok=True)
    h = sha256(native.digest().encode())
    for f in (Path(__file__), folder / "nearby.npz", folder / "nearby.tsv"):
        h.update(f.read_bytes())
    meta = dict(checksum=h.hexdigest(), limit=limit, chunk=5)
    config = work / "validation.json"
    require(
        not config.exists() or json.loads(config.read_text()) == meta,
        "Different checkpoint settings",
    )
    config.write_text(json.dumps(meta, sort_keys=True))
    rows = sample(folder).star.to_list()
    if limit:
        rows = rows[:limit]
    tasks = [(rows[j : j + 5], work / ("nearby_%04d.parquet" % j)) for j in range(0, len(rows), 5)]
    todo = [(q, p) for q, p in tasks if not p.exists()]
    t0 = time.monotonic()
    print("Nearby validation shards", len(tasks), "remaining", len(todo), flush=True)
    if todo:
        with ProcessPoolExecutor(
            max_workers=jobs,
            mp_context=mp.get_context("spawn"),
            initializer=init,
            initargs=(folder,),
        ) as pool:
            pending = [pool.submit(part, q, p) for q, p in todo]
            n = k = 0
            for j, job in enumerate(as_completed(pending), 1):
                nn, nk = job.result()
                n += nn
                k += nk
                if j < 3 or j % 10 == 0 or j == len(todo):
                    print(
                        "%d/%d shards, %d fits, %d admitted, %.1f s"
                        % (j, len(todo), n, k, time.monotonic() - t0),
                        flush=True,
                    )
    r = pd.concat([pd.read_parquet(p) for _, p in tasks], ignore_index=True)
    require(
        len(r) == 32 * len(rows) and not r.duplicated(["star", "trial", "injected"]).any(),
        "Incomplete validation",
    )
    tmp = folder / "nearby.tmp"
    r.sort_values(["star", "trial", "injected"]).to_parquet(
        tmp, index=False, compression="zstd", compression_level=8
    )
    os.replace(tmp, folder / "nearby.parquet")
    print("Completed", len(r), "accepted", r.admitted.sum(), flush=True)


def compute(folder):
    s = sample(folder)
    real = frame().query("design=='hip'").sort_values("star")
    for col in ("source_id", "star", "host_msun", "g", "color", "distance_pc"):
        require(np.array_equal(s[col], real[col]), "Changed validation host " + col)
    require(not s.source_id.isin(s.donor_id).any(), "Schedule leakage")
    a = checked("hip")
    a = a[(a.block == 0) & (a.noise == "synthetic")].reset_index(drop=True)
    r = pd.read_parquet(folder / "nearby.parquet")
    require(r.star.nunique() == 1164 and len(a) == len(r) == 37248, "Bad validation count")
    for col in ("star", "block", "trial", "injected", "true_days", "true_mj", "true_e", "area"):
        require(np.array_equal(a[col], r[col], equal_nan=True), "Unmatched injections " + col)
    r = r.merge(s, on="star", how="left", validate="many_to_one")
    require(
        r.bits.ge(0).equals(r.admitted) and r.solution.notna().equals(r.admitted),
        "Invalid warning mask",
    )
    calibration(r)
    r["selected"] = r.bits.eq(0) & r.fit_mj.ge(5) & r.fit_mj.lt(20)
    r["hit5"] = r.admitted & (r.period_days / r.true_days - 1.0).abs().le(0.05)
    for z in (a, r):
        z["selected_p5"] = z.hit5 & z.selected
        z["centre_fit"] = z.selected & (band(z.period_days, z.host_msun, z.fit_mj) == "centre")
    return a, r


def report(folder, out):
    a, r = compute(folder)
    counts = []
    for group in ["all", *GROUPS]:
        mask = np.ones(len(a), bool) if group == "all" else a.group.eq(group).to_numpy()
        for case, cond in [
            ("control", ~a.injected),
            ("all", a.injected),
            ("main", a.true_mass),
            ("centre", a.true_mass & a.true_band.eq("centre")),
            ("outer", a.true_mass & a.true_band.eq("outer")),
        ]:
            j = mask & cond.to_numpy()
            w = a.area[j].to_numpy()
            cells = a.sky[j].to_numpy()
            for var in (
                ["admitted", "selected"]
                if case == "control"
                else ["admitted", "selected", "hit5", "selected_p5", "centre_fit"]
            ):
                x, y = a[var][j].to_numpy(), r[var][j].to_numpy()
                d = y.astype(float) - x.astype(float)
                by_sky = [
                    np.average(d[cells != u], weights=w[cells != u]) for u in np.unique(cells)
                ]
                counts.append(
                    dict(
                        group=group,
                        case=case,
                        event=var,
                        trials=len(x),
                        stars=a.star[j].nunique(),
                        donors=r.donor_id[j].nunique(),
                        median_sep=r.separation_deg[j].median(),
                        exact=int(x.sum()),
                        nearby=int(y.sum()),
                        both=int((x & y).sum()),
                        exact_rate=np.average(x, weights=w),
                        nearby_rate=np.average(y, weights=w),
                        delta=np.average(d, weights=w),
                        omit_min=min(by_sky),
                        omit_max=max(by_sky),
                    )
                )
    write(counts, "cadence_transfer", out)
    b = pd.DataFrame(counts)
    print(b.query("group=='all' and case=='main'").to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    p.add_argument("--inputs", type=Path, default=INPUT)
    p.add_argument("--work", type=Path, help="Refit and save checkpoints in this directory")
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--prepare-only", action="store_true")
    p.add_argument("--out", type=Path, default=OUTPUT)
    opt = p.parse_args()
    if opt.source:
        prepare(opt.source, opt.inputs)
    if opt.work:
        refit(opt.inputs, opt.work, opt.jobs, opt.limit)
    if not opt.prepare_only and not opt.limit:
        report(opt.inputs, opt.out)
