"""Repeat the 1-300 day search over a discrete eccentric Keplerian grid.

Use an unchanged set of simulated time series across all templates of
one target. The seven benchmarks are the primary group. Three additional
components were picked after seeing the circular results, for diagnosis only.
"""
import argparse
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import orbit_table, targets
from download import ROOT
from epochs import EPOCH
from family import paired
from orbit_limit import basis, best_fit, calibrate
from search import angular, dark_mass, orbit_xy, reflex, score, tail
from survey import N_NULL, NOISE, load_visits, model, prepare

SUPPLEMENT = ["5809399363316630912", "6450595924277607040", "6450595924275742848"]
SHAPES = [(0.0, 0.0)] + [(e, k / n) for e, n in [(0.3, 4), (0.6, 8)] for k in range(n)]


def ellipse(scan, ecc, phase):
    """Whitened, nuisance-projected QR. Phase is mean anomaly / 2pi at J2017.5."""
    if not 0 <= ecc < 1 or not 0 <= phase < 1:
        raise ValueError("Bad orbital shape or phase")
    if ecc == 0.0 and phase == 0.0:
        return basis(scan)
    n = len(scan.t)
    nf = len(scan.freq)
    q = np.empty((nf, 4, n))
    r = np.empty((nf, 4, 4))
    u, v = scan.data[["u", "v"]].to_numpy().T / scan.sigma
    for i in range(0, nf, 384):
        sl = slice(i, i + 384)
        p = scan.period[sl, None]
        # Reduce the mean anomaly before solving Kepler's equation. At one day
        # the raw anomaly spans thousands of radians and loses precision.
        cycles = np.remainder(scan.t / p + phase, 1.0)
        a, b = orbit_xy(EPOCH, 1.0, ecc, -cycles)
        matrix = np.stack([u * a, u * b, v * a, v * b], axis=2)
        design = scan.resid(matrix.transpose(1, 0, 2).reshape(n, -1))
        bank, r[sl] = np.linalg.qr(design.reshape(n, -1, 4).transpose(1, 0, 2))
        q[sl] = bank.transpose(0, 2, 1)
    sv = np.linalg.svd(r, compute_uv=False)
    if np.any(sv[:, 3] <= 1.0e-7 * sv[:, 0]):
        raise ArithmeticError("Singular eccentric trial")
    return q.reshape(-1, n), r, sv[:, 0] ** 2, (sv[:, 0] - sv[:, 3]) / (sv[:, 0] + sv[:, 3])


def trial(job):
    root, t, sample, group, n = job
    sid = t["source_id"]
    h, plx = t["mass_for_sim_mj"], t["parallax_mas"]
    cap = min(0.3 * h, 13.0)
    s = model(sample)
    limits = reflex(s.period, cap, h, plx)
    results = []
    sims = {law: [] for law in NOISE}
    for e, ph in SHAPES:
        factors = ellipse(s, e, ph)
        j, gain, coeff, steps = best_fit(s, limits, factors)
        value = score(gain / s.chi, s.df0)
        size = angular(coeff)[0]
        day = s.period[j]
        folder = root
        if e:
            # A noncircular waveform requires a distinct cache even at fixed P.
            digest = hashlib.sha256(Path(__file__).read_bytes())
            digest.update(np.asarray([e, ph], dtype="f8").tobytes())
            folder = root / "eccentric" / digest.hexdigest()[:16]
            folder.mkdir(exist_ok=True, parents=True)
        simulated = calibrate(folder, s, sid, group, n, limits, factors)
        row = dict(
            source_id=sid,
            name=t["name"],
            tier=t["tier"],
            host_mj=h,
            cap_mj=cap,
            parallax_mas=plx,
            n_visits=len(s.t),
            n_null=n,
            grid_size=len(s.freq),
            ecc=e,
            phase=ph,
            grid_day=day,
            score=value,
            gain=gain,
            axis_mas=size,
            limit_mas=limits[j],
            at_cap=size >= limits[j] * (1.0 - 1.0e-7),
            dark_mj=dark_mass(day, size, h, plx),
            edge=j in (0, len(s.freq) - 1),
            A=coeff[0],
            F=coeff[1],
            B=coeff[2],
            G=coeff[3],
            max_steps=steps,
        )
        for law in NOISE:
            row[law + "_fixed_shape"] = tail(simulated[law], value)
            sims[law].append(simulated[law])
        results.append(row)
        print(t["name"], e, ph, "day", round(day, 4), "score", round(float(value), 4), flush=True)
        del factors
    return results, {law: np.max(sims[law], axis=0) for law in NOISE}


def summarize(out, entries):
    fits = pd.DataFrame([r for records, _ in entries for r in records])
    fits.to_csv(out / "eccentric_grid.csv", index=False, float_format="%.10g")
    matches = pd.DataFrame([max(records, key=lambda r: r["score"]) for records, _ in entries])
    subset = (matches.tier == "benchmark").to_numpy()
    for law in NOISE:
        sims = np.stack([draws[law] for _, draws in entries])
        for key, keep in [("ten", np.ones(len(entries), bool)), ("bench", subset)]:
            p, q, raw = paired(matches.loc[keep, "score"].to_numpy(), sims[keep])
            if key == "ten":
                matches[law + "_source"] = p
            matches.loc[keep, law + "_" + key] = raw
            matches.loc[keep, law + "_rank_" + key] = q
    matches.sort_values("score", ascending=False).to_csv(
        out / "eccentric.csv", index=False, float_format="%.10g"
    )


def process(root, out, meta, samples, shared, draws, workers=1):
    chosen = meta[(meta.tier == "benchmark") | (meta.source_id.isin(SUPPLEMENT))]
    jobs = [
        (root, t, samples[t["source_id"]], shared[t["source_id"]], draws)
        for t in chosen.sort_values("source_id").to_dict("records")
        if t["source_id"] in samples
    ]
    if len(jobs) != 10 or sum(t["tier"] == "benchmark" for _, t, _, _, _ in jobs) != 7:
        raise ValueError("Unexpected benchmark coverage")
    out.mkdir(exist_ok=True, parents=True)
    if workers == 1:
        results = list(map(trial, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(trial, jobs))
    summarize(out, results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--draws", type=int, default=N_NULL)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, shared = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, meta, samples, shared, args.draws, args.workers)


if __name__ == "__main__":
    main()
