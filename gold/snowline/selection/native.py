"""Blind OpenOrbit v2.4 refits. Independent host/block seeds and restartable tasks."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
import multiprocessing as mp
import os
from pathlib import Path
import time

for _k in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_k] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"
PILOT = HERE.parent / "recovery/pilot.csv.gz"
MJ = 1047.35
BASE_SEED = 261223071
# Two draws per interval in the main mass range and two each inside/outside
# that range. The exact log-area of a stratum is attached to every draw.
P_EDGES = np.array([100.0, 500.0, 900.0, 1300.0, 1800.0, 2800.0, 8000.0])
K = len(P_EDGES) - 1
STATE = {}
PROFILES = ("real", "replay", "field", "target", "hip", "twins")
FIELDS = (
    "period_days sigma_period_days eccentricity sigma_eccentricity a0_mas "
    "sigma_a0_mas parallax_corrected_mas mass_function_msun lp_a0_over_error "
    "lp_P_16 lp_P_50 lp_P_84 reduced_chi2_orbit triage_chi2_dof"
).split()


def dark_mass(fm, m1):
    """Dark secondary in M_J from f = m2^3 / (M1+m2)^2. No true orbit enters."""
    if not np.isfinite(fm) or fm <= 0:
        return np.nan
    a = np.cbrt(fm / m1)
    q = a + a ** 3
    for _ in range(15):
        w = (q / (1 + q)) ** 2
        step = (q * w - a ** 3) / (w * (1 + 2 / (1 + q)))
        q -= step
        if abs(step) < 2.0e-14 * q:
            break
    return q * m1 * MJ


def draw_grid(sid, profile, block):
    """Randomized period strata, log-flat mass, e in [0,.9), random phase and poles."""
    g = np.random.default_rng([BASE_SEED, int(sid), PROFILES.index(profile), block, 1])
    lo = np.r_[P_EDGES[:-1], 100.0, 100.0]
    hi = np.r_[P_EDGES[1:], 8000.0, 8000.0]
    ml = np.r_[np.full(K, 5.0), 2.0, 20.0]
    mh = np.r_[np.full(K, 20.0), 5.0, 50.0]
    a = np.tile(np.arange(K + 2), 2)
    n = len(a)
    period = np.exp(g.uniform(np.log(lo[a]), np.log(hi[a])))
    mass = np.exp(g.uniform(np.log(ml[a]), np.log(mh[a])))
    e = g.uniform(0, 0.9, n)
    phi, om, node = g.uniform(0, 2 * np.pi, (3, n))
    ci = g.uniform(-1, 1, n)
    w = np.log(hi[a] / lo[a]) * np.log(mh[a] / ml[a]) / 2.0
    if profile == "twins":
        # Keep total flux and inferred single-star mass fixed. Draw near-equal
        # components at q=0.96..1, using L_G proportional to M^4 for this stress test.
        n = 2 * K
        a = np.tile(np.arange(K), 2)
        period = np.exp(g.uniform(np.log(lo[a]), np.log(hi[a])))
        q = g.uniform(0.96, 1.0, n)
        w = np.log(hi[a] / lo[a]) / 2.0
        return np.column_stack(
            [np.arange(n), period, q, e[:n], phi[:n], om[:n], node[:n], ci[:n], w]
        )
    return np.column_stack([np.arange(n), period, mass, e, phi, om, node, ci, w])


def replay_geometry(sid, trial):
    """Recreate GJCC angles after the three full-length P, m and e vectors."""
    n = int(trial.n_geom.iloc[0])
    rng = np.random.default_rng(np.random.SeedSequence([619122026, int(sid)]))
    rng.random((3, n))
    phi, om, node = rng.uniform(0, 2 * np.pi, (3, n))
    ci = rng.uniform(-1, 1, n)
    j = trial.j.to_numpy(dtype=int)
    return np.column_stack(
        [
            j,
            trial.days,
            trial.mass_mj,
            trial.e,
            phi[j],
            om[j],
            node[j],
            ci[j],
            np.full(len(j), np.nan),
        ]
    )


def block_noise(s, a, profile, block, n):
    """Synthetic paired visits and an alternative wild bootstrap on real HipDR4 transits."""
    rng = np.random.default_rng([BASE_SEED, int(s.source_id), PROFILES.index(profile), block, 2])
    t, psi, pf, sig = (a[k] for k in ("t", "psi", "pf", "sigma"))
    visit = np.r_[0, np.cumsum(np.diff(t) * 365.25 > 4)]
    nv = int(visit[-1] + 1)
    z = sig * rng.normal(size=(n, len(t)))
    z += 0.30 * np.median(sig) * rng.normal(size=(n, nv))[:, visit]
    z += 3.5 * sig * rng.normal(size=z.shape) * (rng.random(z.shape) < 0.01)
    yield "synthetic", z
    if profile != "hip":
        return
    # The HipDR4 stars were acceleration-selected. Remove the constant,
    # proper-motion, acceleration, jerk and parallax fit before sign flips.
    # Preserve spatial terms orthogonal to it. Use a leverage adjustment.
    m = np.column_stack([trig(psi) * t ** k for k in range(4) for trig in (np.sin, np.cos)] + [pf])
    spatial = np.column_stack(
        [np.cos(3 * psi), np.sin(3 * psi), np.cos(5 * psi), np.sin(5 * psi), a["tmpl"]]
    )
    q, _ = np.linalg.qr(m / sig[:, None], mode="reduced")
    u = spatial / sig[:, None]
    u = u - q @ (q.T @ u)
    usa, sv, _ = np.linalg.svd(u, full_matrices=False)
    u = usa[:, sv > sv.max() * 1.0e-9]
    basis = np.column_stack([q, u])
    y = a["y"] / sig
    resid = (y - basis @ (basis.T @ y)) / np.sqrt(np.maximum(0.01, 1.0 - (basis ** 2).sum(axis=1)))
    angle = u @ (u.T @ y)
    signs = 2 * rng.integers(0, 2, (n, nv)) - 1
    yield "residual", sig * (resid[None, :] * signs[:, visit] + angle[None, :])


def twin_masses(inferred_host, q):
    first = inferred_host / (1.0 + q ** 4) ** 0.25
    return first, q * first, q ** 4


def injected(s, a, geom, profile):
    _, p, m, e, phi, om, node, ci, _ = geom
    # Keep the small nominal GM convention difference only in the matched replay.
    m2 = m * (0.00095459423 if profile == "replay" else 1.0 / MJ)
    if profile == "twins":
        first, m2, ratio = twin_masses(s.host_msun, m)
        frac = m2 / (first + m2) - ratio / (1.0 + ratio)
        alpha = (1000.0 / s.distance_pc) * np.cbrt((first + m2) * (p / 365.25) ** 2) * frac
    else:
        alpha = (
            (1000.0 / s.distance_pc)
            * np.cbrt((s.host_msun + m2) * (p / 365.25) ** 2)
            * m2
            / (s.host_msun + m2)
        )
    dr = STATE["dr"]
    A, B, F, G = dr.thiele_innes(alpha, np.arccos(ci), node, om)
    # epoch/run.py uses M(t) = 2 pi t / P + phi. The native Tp has the opposite sign.
    return dr.model_al(
        a["t"],
        a["psi"],
        a["pf"],
        0.0,
        period=p,
        ecc=e,
        Tp=(-1 if profile == "replay" else 1) * p * phi / (2 * np.pi),
        A=A,
        B=B,
        F=F,
        G=G,
        c_funcs=STATE["c"],
    )


def solve(s, a, y, real=False, detailed=False):
    """The only fitting entry point. No trial parameters are supplied."""
    r = STATE["dr"].fit_catalog_solution(
        a["t"],
        a["psi"],
        a["pf"],
        y,
        a["sigma"] / s.k,
        s.g,
        s.color,
        np.nan if real else 0.0,
        source_id=int(s.source_id),
        transit_id=a["transit_id"],
        ipd_frac_multi_peak=s.ipd,
        run_jackknife="auto",
    )
    if not np.isclose(r["k"], s.k, rtol=1.0e-6):
        raise ValueError("Changed error scaling")
    accepted = bool(r["in_catalog"])
    if accepted != ("flag_bits" in r):
        raise ValueError("Unexpected warning convention")
    row = dict(
        status=r["status"],
        admitted=accepted,
        bits=int(r.get("flag_bits", -1)),
        triage=bool(r["triage_pass"]),
        template=bool(r["template_used"]),
        first_pass=bool(r["first_pass"]),
        rule_A=bool(r["rule_A"]),
        n_clipped=int(r.get("n_clipped", 0) or 0),
    )
    for k in FIELDS:
        row[k] = r.get(k, np.nan)
    row["fit_mj"] = dark_mass(row["mass_function_msun"], s.host_msun)
    if accepted and (not np.isfinite(row["period_days"]) or row["period_days"] <= 0):
        raise ValueError("Catalog orbit lacks a period")
    if detailed:
        row["solution"] = None
        if accepted:
            # 12 best-fitting parameters, then the lower triangle in row order.
            # The template parameter, when present, has been marginalized out.
            pars = np.asarray(r["parameters"])
            cov = np.asarray(r["covariance"])
            if pars.shape != (12,) or cov.shape != (12, 12):
                raise RuntimeError("Unexpected OpenOrbit parameter format")
            row["solution"] = np.r_[pars, cov[np.tril_indices(12)]].astype("<f8").tobytes()
    return row


def unpack(payload):
    vals = np.frombuffer(payload, dtype="<f8")
    if len(vals) != 90:
        raise ValueError("Expected the 12-element fit and 78 covariance entries")
    c = np.zeros((12, 12))
    c[np.tril_indices(12)] = vals[12:]
    return vals[:12], c + np.tril(c, -1).T


def start():
    import gaiamock as gm
    import gaiamock.dr4 as dr
    from gaiamock.dr4.catalog import c_funcs

    if gm.__version__ != "1.1.0":
        raise RuntimeError("This experiment requires gaiamock==1.1.0")
    hosts = pd.read_csv(
        INPUT / "hosts.tsv", sep="\t", float_precision="round_trip", dtype={"region": str}
    )
    if not np.array_equal(hosts.star, np.arange(len(hosts))):
        raise ValueError("Unexpected host indexing")
    with np.load(INPUT / "transits.npz", allow_pickle=False) as z:
        transits = dict(z)
    pilot = pd.read_csv(PILOT)
    STATE.update(
        dr=dr,
        c=c_funcs(),
        hosts=list(hosts.itertuples(index=False)),
        a=transits,
        pilot={int(i): x for i, x in pilot.groupby("source_id")},
    )


def data(j):
    s = STATE["hosts"][j]
    a = STATE["a"]
    lo, hi = a["offsets"][j : j + 2]
    return s, {k: v[lo:hi] for k, v in a.items() if k != "offsets"}


def run_host(profile, block, j):
    s, a = data(j)
    if profile == "real":
        return [dict(star=j, **solve(s, a, a["y"], True))]
    if profile == "replay":
        d = STATE["pilot"].get(int(s.source_id))
        if d is None:
            return []
        geom = replay_geometry(s.source_id, d)
    else:
        geom = draw_grid(s.source_id, profile, block)
    ys = (1000.0 / s.distance_pc) * a["pf"]
    signals = [injected(s, a, x, profile) for x in geom]
    records = []
    for noise, z in block_noise(s, a, profile, block, len(geom)):
        for x, signal, eps in zip(geom, signals, z):
            tid, p, m, e, phi, om, node, ci, w = x
            b = ys + eps
            for present, y in [(False, b), (True, b + signal)]:
                rec = dict(
                    star=j,
                    block=block,
                    trial=int(tid),
                    noise=noise,
                    injected=present,
                    true_days=p if present else np.nan,
                    true_mj=m if present else np.nan,
                    true_e=e if present else np.nan,
                    area=w,
                )
                if profile == "twins":
                    rec["q_true"] = m if present else np.nan
                    rec["true_mj"] = twin_masses(s.host_msun, m)[1] * MJ if present else np.nan
                records.append(dict(**rec, **solve(s, a, y, detailed=profile != "replay")))
    return records


def run_part(job):
    profile, block, ids, path = job
    rows = [r for j in ids for r in run_host(profile, block, j)]
    frame = pd.DataFrame(rows)
    if not len(frame):
        raise ValueError("Empty shard")
    if "solution" in frame and not frame.admitted.any():
        frame = frame.drop(columns=["solution"]).assign(solution=None)
    tmp = path.with_suffix(".tmp")
    frame.to_parquet(tmp, compression="zstd", index=False)
    os.replace(tmp, path)
    return len(frame), int(frame.admitted.sum())


def digest():
    h = sha256()
    for p in [Path(__file__), INPUT / "hosts.tsv", INPUT / "transits.npz", PILOT]:
        h.update(p.read_bytes())
    return h.hexdigest()


def tasks(profile, blocks, dest, limit, chunk):
    hosts = pd.read_csv(INPUT / "hosts.tsv", sep="\t")
    design = {"replay": "field", "real": "hip", "twins": "target"}.get(profile, profile)
    stars = hosts[hosts.design.eq(design)].star.to_numpy()
    if limit:
        stars = stars[:limit]
    folder = dest / profile
    folder.mkdir(parents=True, exist_ok=True)
    meta = {"sha256": digest(), "profile": profile, "limit": limit, "chunk": chunk}
    config = folder / "config.json"
    if config.exists() and json.loads(config.read_text()) != meta:
        raise ValueError("Inputs or settings changed. Use another checkpoint directory.")
    config.write_text(json.dumps(meta, sort_keys=True))
    for b in range(blocks):
        for i in range(0, len(stars), chunk):
            yield (profile, b, stars[i : i + chunk], folder / ("%03d_%05d.parquet" % (b, i)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("profile", choices=PROFILES)
    p.add_argument("--blocks", type=int, default=1)
    p.add_argument("--limit", type=int, default=0, help="Only for small smoke runs")
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--chunk", type=int, default=8)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, default=INPUT)
    args = p.parse_args()
    if args.profile in ("replay", "real") and args.blocks != 1:
        p.error("The replay and real-data checks each have one block")
    if args.limit and args.out.resolve() == INPUT.resolve():
        p.error("Specify a different --out for a limited run")
    begin = time.monotonic()
    jobs = list(tasks(args.profile, args.blocks, args.work, args.limit, args.chunk))
    todo = [j for j in jobs if not j[-1].exists()]
    print("Profile", args.profile, "shards", len(jobs), "remaining", len(todo), flush=True)
    if todo:
        ctx = mp.get_context("spawn")
        with ProcessPoolExecutor(max_workers=args.jobs, mp_context=ctx, initializer=start) as pool:
            futures = [pool.submit(run_part, j) for j in todo]
            n = k = 0
            for i, fut in enumerate(as_completed(futures), 1):
                r, c = fut.result()
                n += r
                k += c
                if i <= 3 or i % 10 == 0 or i == len(futures):
                    print(
                        "%d/%d shards, %d fits, %d admitted, %.1f s"
                        % (i, len(todo), n, k, time.monotonic() - begin),
                        flush=True,
                    )
    a = pd.concat([pd.read_parquet(j[-1]) for j in jobs], ignore_index=True)
    keys = ["star"] if args.profile == "real" else ["star", "block", "trial", "noise", "injected"]
    if a.duplicated(keys).any():
        raise ValueError("Duplicate fit")
    if args.profile not in ("real", "replay"):
        per = {"hip": 64, "twins": 24}.get(args.profile, 32) * args.blocks
        if not a.groupby("star").size().eq(per).all():
            raise ValueError("Incomplete grid")
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / (args.profile + ".parquet")
    tmp = path.with_suffix(".tmp")
    a.sort_values(keys).to_parquet(tmp, index=False, compression="zstd", compression_level=8)
    os.replace(tmp, path)
    print(
        path,
        len(a),
        "fits",
        a.admitted.sum(),
        "accepted",
        a.bits.eq(0).sum(),
        "zero warnings",
        "seconds",
        round(time.monotonic() - begin, 1),
        flush=True,
    )


if __name__ == "__main__":
    main()
