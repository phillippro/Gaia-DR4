"""Blind paired injections on actual DR4 schedules, including 1,299 field stars."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import multiprocessing as mp
import os
from pathlib import Path
import time

import native as nt  # Sets one BLAS thread before numpy is imported.
import numpy as np
import pandas as pd
from dr4_epochs import DIRECT, EPOCH_NAMES
from frames import INPUT, require
from real_dr4 import corrected

TAGS = dict(target=("target",), field=("field", "validation"), twins=("target",), replay=("field",))
EXTRA = "lp_ess lp_P_025 lp_P_975 lp_prob_P_gt_1p3 gap runner_up_period parallax_fitted_mas parallax_bias_mas".split()
ARCHIVE_MJ = 1.0 / 0.00095459423


def frame(tag, folder=DIRECT):
    return pd.read_csv(
        folder / (tag + "_hosts.tsv"), sep="\t", float_precision="round_trip", dtype={"region": str}
    )


def start(profile, folder=DIRECT):
    import gaiamock as gm
    import gaiamock.dr4 as dr
    from gaiamock.dr4.catalog import c_funcs

    if gm.__version__ != "1.1.0":
        raise RuntimeError("OpenOrbit v2.4 solver required")
    nt.STATE.update(dr=dr, c=c_funcs(), hosts={}, epochs={}, gs={}, obs={}, pilot={})
    for tag in TAGS[profile]:
        stars = frame(tag, folder)
        epochs = pd.read_parquet(folder / (tag + "_epochs.parquet"))
        gs = pd.read_csv(
            folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
        )
        obs = pd.read_parquet(folder / (tag + "_real.parquet")).set_index("source_id")
        require(
            set(stars.source_id) == set(gs.index) == set(obs.index) == set(epochs.source_id),
            "Source mismatch",
        )
        nt.STATE["hosts"].update({s.star: s for s in stars.itertuples(index=False)})
        nt.STATE["gs"].update(gs.to_dict(orient="index"))
        nt.STATE["obs"].update(obs.to_dict(orient="index"))
        nt.STATE["epochs"].update(
            {
                sid: {k: np.ascontiguousarray(v[k].to_numpy()) for k in EPOCH_NAMES}
                for sid, v in epochs.groupby("source_id")
            }
        )
    if profile == "replay":
        nt.STATE["pilot"] = {int(i): x for i, x in pd.read_csv(nt.PILOT).groupby("source_id")}
        nt.STATE["parallax"] = pd.read_csv(
            INPUT / "field.csv.gz", index_col="source_id", float_precision="round_trip"
        ).parallax_mas.to_dict()


def data(j):
    s = nt.STATE["hosts"][j]
    a = nt.STATE["epochs"][s.source_id].copy()
    g = nt.STATE["gs"][s.source_id]
    fit = nt.STATE["obs"][s.source_id]
    a["sigma"] = s.k * a["error"]
    a["tmpl"] = nt.STATE["dr"].field_template(a["t"], a["transit_id"], s.color)
    require(
        len(a["t"]) == s.n and s.source_id == s.donor_id and np.all(a["sigma"] > 0),
        "Misaligned epochs",
    )
    return s, a, g, fit


def basis(a):
    """Numerically rank-revealing orthogonal basis, invariant to column units."""
    scale = np.linalg.norm(a, axis=0)
    keep = scale > 0
    u, v, _ = np.linalg.svd(a[:, keep] / scale[keep], full_matrices=False)
    return u[:, v > v.max() * 1e-9]


def residuals(s, a, g, fit):
    """Detrend one star. Project out *its own* catalogued orbit before a new injection.

    For admitted orbits, use local derivatives to account for the fitted
    nonlinear parameters in HC2. Retain the spatial component orthogonal to
    the fitted motion. Visit sign flips leave the epochs and errors intact.
    """
    from gaiamock.dr4.long_period import _design

    t, psi, pf, sig = (a[k] for k in ("t", "psi", "pf", "sigma"))
    y = corrected(g, [t, psi, pf, a["y"]], fit["perspective_corrected"])
    if fit["admitted"]:
        theta, _ = nt.unpack(fit["solution"])
        p, e, phi = theta[5:8]
        coef = theta[[9, 11, 8, 10]]

        def motion(w):
            return _design(t, psi, pf, *w)[:, -4:] @ coef

        X = _design(t, psi, pf, p, phi, e)
        y = y - X[:, -4:] @ coef
        w = np.array([p, phi, e])
        diff = []
        for h in np.diag([1e-5 * p, 1e-5, 1e-5]):
            low, high = w - h, w + h
            low[2] = max(0.0, low[2])
            high[2] = min(1.0 - 1.0e-10, high[2])
            diff.append((motion(high) - motion(low)) / np.linalg.norm(high - low))
        X = np.column_stack([X, *diff])
    else:
        X = np.column_stack([f(psi) * t ** k for k in range(4) for f in (np.sin, np.cos)] + [pf])
    spatial = np.column_stack(
        [np.cos(3 * psi), np.sin(3 * psi), np.cos(5 * psi), np.sin(5 * psi), a["tmpl"]]
    )
    q = basis(X / sig[:, None])
    u = spatial / sig[:, None]
    u = basis(u - q @ (q.T @ u))
    joint = np.column_stack([q, u])
    z = y / sig
    lever = (joint ** 2).sum(axis=1)
    r = sig * (z - joint @ (joint.T @ z)) / np.sqrt(np.maximum(0.01, 1.0 - lever))
    angle = sig * (u @ (u.T @ z))
    require(np.isfinite(r).all() and np.isfinite(angle).all(), "Invalid residual bootstrap")
    return r, angle


def noises(s, a, g, fit, profile, block, n):
    # Keep the same intrinsic orbits, synthetic noise law and RNG keys as the cadence transfer.
    yield next(nt.block_noise(s, a, profile, block, n))
    t = a["t"]
    visits = np.r_[0, np.cumsum(np.diff(t) * 365.25 > 4.0)]
    rng = np.random.default_rng(
        [nt.BASE_SEED, int(s.source_id), nt.PROFILES.index(profile), block, 3]
    )
    r, angle = residuals(s, a, g, fit)
    signs = 2 * rng.integers(0, 2, (n, int(visits[-1]) + 1)) - 1
    yield "residual", r[None, :] * signs[:, visits] + angle[None, :]


def replay(s, a, geom, trial):
    """GJCC v0.6 five-parameter + angular residual model, with its complete RNG stream."""
    n = int(trial.n_geom.iloc[0])
    j = trial.j.to_numpy(dtype=int)
    rng = np.random.default_rng([619122026, int(s.source_id)])
    rng.random((7, n))  # full P, mass, e, phi, omega, node, cos(i) vectors
    t, psi, pf, sig, y = (a[k] for k in ("t", "psi", "pf", "sigma", "y"))
    group = np.r_[0, np.cumsum(np.diff(t) * 365.25 > 4.0)]
    nv = int(group[-1] + 1)
    gauss = rng.normal(size=(n, len(t))) * sig
    gauss += 0.30 * np.median(sig) * rng.normal(size=(n, nv))[:, group]
    gauss += 3.5 * sig * rng.normal(size=gauss.shape) * (rng.random(gauss.shape) < 0.01)
    yield "synthetic", gauss[j]
    sn, cs = np.sin(psi), np.cos(psi)
    X = np.column_stack(
        [
            sn,
            cs,
            t * sn,
            t * cs,
            pf,
            np.cos(3 * psi),
            np.sin(3 * psi),
            np.cos(5 * psi),
            np.sin(5 * psi),
        ]
    )
    Q = np.linalg.qr(X / sig[:, None], mode="reduced")[0]
    b = Q.T @ (y / sig)
    angle = sig * (Q[:, 5:] @ b[5:])
    r = (y - sig * (Q @ b)) / np.sqrt(np.maximum(0.01, 1.0 - (Q ** 2).sum(axis=1)))
    signs = 2 * rng.integers(0, 2, (n, nv)) - 1
    yield "empirical", r[None, :] * signs[j][:, group] + angle[None, :]


def solve(s, a, g, y):
    """Period search, selection, warning masks and covariance, blind to the injection."""
    r = nt.STATE["dr"].fit_catalog_solution(
        a["t"],
        a["psi"],
        a["pf"],
        y,
        a["error"],
        s.g,
        s.color,
        g["tentative_parallax_bias"],
        source_id=int(s.source_id),
        transit_id=a["transit_id"],
        ipd_frac_multi_peak=s.ipd,
        run_jackknife="auto",
    )
    require(np.isclose(r["k"], s.k, rtol=1e-6), "Wrong noise scale")
    ok = bool(r["in_catalog"])
    require(ok == ("flag_bits" in r), "Missing flag mask")
    row = dict(
        status=r["status"],
        admitted=ok,
        bits=int(r.get("flag_bits", -1)),
        triage=bool(r["triage_pass"]),
        template=bool(r["template_used"]),
        first_pass=bool(r["first_pass"]),
        rule_A=bool(r["rule_A"]),
        n_clipped=int(r.get("n_clipped", 0) or 0),
        solution=None,
    )
    for key in nt.FIELDS + EXTRA:
        row[key] = r.get(key, np.nan)
    row["fit_mj"] = nt.dark_mass(row["mass_function_msun"], s.host_msun)
    row["archive_mj"] = np.nan
    if ok:
        # The upstream working list uses fitted parallax before the DR4 bias correction.
        raw = (r["a0_mas"] / r["parallax_fitted_mas"]) ** 3 / (r["period_days"] / 365.25) ** 2
        row["archive_mj"] = nt.dark_mass(raw, s.host_msun) * (ARCHIVE_MJ / nt.MJ)
        v = np.r_[r["parameters"], r["covariance"][np.tril_indices(12)]]
        require(len(v) == 90 and row["period_days"] > 0, "Invalid accepted orbit")
        row["solution"] = v.astype("<f8").tobytes()
    return row


def run_host(profile, block, j):
    s, a, g, fit = data(j)
    if profile == "replay":
        d = nt.STATE["pilot"][s.source_id]
        geom = nt.replay_geometry(s.source_id, d)
        noise = replay(s, a, geom, d)
        pi = nt.STATE["parallax"][s.source_id]
        bias = g["tentative_parallax_bias"]
        bias = bias if np.isfinite(bias) else 0.0
    else:
        geom = nt.draw_grid(s.source_id, profile, block)
        noise = noises(s, a, g, fit, profile, block, len(geom))
        pi = 1000.0 / s.distance_pc
        bias = nt.STATE["dr"].fill_parallax_bias(g["tentative_parallax_bias"], s.g, s.color)[0]
    baseline = (pi + bias) * a["pf"]
    signals = [nt.injected(s, a, x, profile) for x in geom]
    records = []
    for label, eps in noise:
        for x, signal, z in zip(geom, signals, eps):
            trial, p, m, e, phi, om, node, ci, w = x
            b = baseline + z
            for present, y in [(False, b), (True, b + signal)]:
                rec = dict(
                    star=int(j),
                    block=int(block),
                    trial=int(trial),
                    noise=label,
                    injected=present,
                    true_days=p if present else np.nan,
                    true_mj=m if present else np.nan,
                    true_e=e if present else np.nan,
                    area=w,
                )
                if profile == "twins":
                    rec["q_true"] = m if present else np.nan
                    rec["true_mj"] = (
                        nt.twin_masses(s.host_msun, m)[1] * nt.MJ if present else np.nan
                    )
                records.append(dict(**rec, **solve(s, a, g, y)))
    return records


def put(table, path):
    tmp = path.with_suffix(".tmp")
    table.to_parquet(tmp, index=False, compression="zstd", compression_level=6)
    os.replace(tmp, path)


def run_part(job):
    profile, b, stars, path = job
    a = pd.DataFrame([r for j in stars for r in run_host(profile, b, j)])
    require(len(a) > 0, "Empty shard")
    put(a, path)
    return len(a), int(a.admitted.sum())


def digest(profile, folder):
    h = sha256()
    files = [
        Path(__file__),
        Path(nt.__file__),
        Path(__file__).with_name("real_dr4.py"),
        INPUT / "gaiamock_blobs.tsv",
    ]
    for tag in TAGS[profile]:
        files.extend(
            folder / (tag + suffix)
            for suffix in ("_hosts.tsv", "_source.csv.gz", "_epochs.parquet", "_real.parquet")
        )
    if profile == "replay":
        files.extend([nt.PILOT, INPUT / "field.csv.gz"])
    for p in files:
        h.update(p.read_bytes())
    return h.hexdigest()


def run(args):
    begin = time.monotonic()
    profile = args.profile
    path = args.work / profile
    path.mkdir(exist_ok=True, parents=True)
    plan = dict(
        profile=profile, digest=digest(profile, args.folder), limit=args.limit, chunk=args.chunk
    )
    cfg = path / "config.json"
    if cfg.exists() and json.loads(cfg.read_text()) != plan:
        raise ValueError("Different inputs or settings. Start with a fresh checkpoint path.")
    cfg.write_text(json.dumps(plan, sort_keys=True))
    stars = np.sort(
        np.concatenate([frame(tag, args.folder).star.to_numpy() for tag in TAGS[profile]])
    )
    if args.limit:
        stars = stars[: args.limit]
    jobs = [
        (profile, b, stars[i : i + args.chunk], path / ("%03d_%05d.parquet" % (b, i)))
        for b in range(args.blocks)
        for i in range(0, len(stars), args.chunk)
    ]
    todo = [j for j in jobs if not j[-1].exists()]
    print(profile, "shards", len(jobs), "remaining", len(todo), flush=True)
    if todo:
        with ProcessPoolExecutor(
            max_workers=args.jobs,
            mp_context=mp.get_context("spawn"),
            initializer=start,
            initargs=(profile, args.folder),
        ) as pool:
            futures = [pool.submit(run_part, j) for j in todo]
            n = count = 0
            for i, f in enumerate(as_completed(futures), 1):
                l, k = f.result()
                n += l
                count += k
                if i <= 3 or i % 10 == 0 or i == len(todo):
                    print(
                        "%d/%d shards, %d fits, %d admitted, %.1f s"
                        % (i, len(todo), n, count, time.monotonic() - begin),
                        flush=True,
                    )
    a = pd.concat([pd.read_parquet(j[-1], use_threads=False) for j in jobs], ignore_index=True)
    keys = ["star", "block", "trial", "noise", "injected"]
    require(not a.duplicated(keys).any() and a.star.nunique() == len(stars), "Bad fit count")
    require(a.solution.notna().equals(a.admitted), "Missing solution")
    if profile != "replay":
        n = 48 if profile == "twins" else 64
        require(a.groupby("star").size().eq(n * args.blocks).all(), "Incomplete grid")
    elif not args.limit:
        require(len(a) == 4 * 11974, "Incomplete GJCC replay")
    args.out.mkdir(exist_ok=True, parents=True)
    dest = args.out / (profile + ".parquet")
    put(a.sort_values(keys), dest)
    print(
        dest,
        len(a),
        "fits",
        a.admitted.sum(),
        "admitted",
        a.bits.eq(0).sum(),
        "unflagged",
        time.monotonic() - begin,
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", choices=TAGS.keys())
    p.add_argument("--blocks", type=int, default=1)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--chunk", type=int, default=3)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--folder", type=Path, default=DIRECT)
    p.add_argument("--out", type=Path, default=DIRECT)
    p.add_argument("--work", type=Path, required=True)
    args = p.parse_args()
    if args.profile == "replay" and args.blocks != 1:
        p.error("GJCC has one replay block")
    if args.limit and args.out.resolve() == DIRECT.resolve():
        p.error("Use a separate output folder for a smoke test")
    run(args)
