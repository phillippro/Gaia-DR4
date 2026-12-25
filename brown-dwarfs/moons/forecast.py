"""Noise calibration of five chronological prediction folds on a blind 1-300 d grid.

No period, phase, eccentricity, orientation or nuisance coefficient is shared
across folds. Reuse the same simulated observations on overlapping training sets.
The seven benchmarks form a group. The other object is a separate diagnostic.
"""
import argparse
import hashlib
import inspect
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import orbit_table, table, targets
from download import ROOT
from eccentric import SHAPES, ellipse
from epochs import EPOCH, blocks
from family import paired
from followup import B16, WIDE
from orbit_limit import maxima
from search import Scan, orbit_xy, reflex
from shared_noise import common
from shared_noise import simulate as red_noise
from survey import N_NULL, NOISE, draw, load_visits, model, prepare

LAWS = (*NOISE, "correlated")


def winners(s, z, limits, templates=SHAPES):
    """For each observed or simulated column select the orbit on training data."""
    n = z.shape[1]
    quality = np.full(n, -np.inf)
    index = np.full(n, -1, int)
    form = np.full(n, -1, int)
    coeff = np.empty((n, 4))
    for i, (e, ph) in enumerate(templates):
        q, r, large, factor = ellipse(s, e, ph)
        for start in range(0, n, 96):
            sl = slice(start, start + 96)
            a = q @ np.ascontiguousarray(z[:, sl])
            gain, j, c, _ = maxima(a.reshape(len(s.freq), 4, -1), r, limits, large, factor, 1.0e-10)
            best = gain > quality[sl]
            quality[sl][best] = gain[best]
            index[sl][best] = j[best]
            coeff[sl][best] = c[best]
            form[sl][best] = i
    if np.any(form < 0) or np.any(index < 0):
        raise ValueError("Missing training maximum")
    ecc, phase = np.asarray(templates)[form].T
    return s.period[index], ecc, phase, coeff, quality


def forecast(whole, use, y, host, plx, low=1.0, high=300.0, oversample=5, templates=SHAPES):
    """Predict the complement of use for each column of *whitened* data y."""
    train = Scan(
        whole.data[use],
        whole.x[use],
        sigma=whole.sigma[use],
        low=low,
        high=high,
        oversample=oversample,
    )
    limits = reflex(train.period, min(0.3 * host, 13.0), host, plx)
    z = train.resid(y[use])
    p, e, ph, c, gain = winners(train, z, limits, templates)
    u, v = whole.data[["u", "v"]].to_numpy().T / whole.sigma
    simulated = np.empty_like(y)
    for start in range(0, len(p), 1024):
        sl = slice(start, start + 1024)
        cycles = np.remainder(whole.t[:, None] / p[sl] + ph[sl], 1.0)
        a, b = orbit_xy(EPOCH, 1.0, e[sl], -cycles)
        ce, se, cn, sn = c[sl].T
        simulated[:, sl] = u[:, None] * (ce * a + se * b) + v[:, None] * (cn * a + sn * b)
    # This includes nuisance extrapolation on the omitted interval.
    # The same training matrix is used under both hypotheses.
    base = np.linalg.pinv(train.w)
    project = whole.w[~use] @ base
    diff = y[~use] - project @ y[use]
    alt = diff - (simulated[~use] - project @ simulated[use])
    check = z - train.resid(simulated[use])
    check_gain = np.sum(z * z - check * check, axis=0)
    np.testing.assert_allclose(gain, check_gain, rtol=1.0e-7, atol=1.0e-7)
    return np.array([np.sum(diff * diff, axis=0), np.sum(alt * alt, axis=0), p, e, ph])


def retrieve(root, sid, scan, keep, y, host, plx):
    digest = hashlib.sha256()
    for fun in [forecast, winners]:
        digest.update(inspect.getsource(fun).encode())
    for file in ["epochs", "search", "eccentric", "orbit_limit"]:
        digest.update((ROOT / (file + ".py")).read_bytes())
    for a in (scan.t, scan.x, scan.sigma, scan.data[["u", "v"]].to_numpy(), keep, y, [host, plx]):
        digest.update(np.ascontiguousarray(a).tobytes())
    folder = root / "forecast"
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / (sid + "-" + digest.hexdigest()[:20] + ".npz")
    if not path.is_file():
        stats = forecast(scan, keep, y, host, plx)
        if not np.isfinite(stats).all():
            raise ArithmeticError("Problem with out-of-sample scores")
        with tempfile.NamedTemporaryFile(dir=folder, suffix=".part.npz", delete=False) as tmp:
            np.savez(tmp, stats=stats)
        Path(tmp.name).replace(path)
    with np.load(path, allow_pickle=False) as cache:
        return cache["stats"]


def metrics(errors, spans):
    """Frequency clusters use no period from the full sample.

    Count the largest number of intersecting intervals around the five
    training winners, each with half-width 0.5 / T_train. A maximum
    intersection includes the left edge of at least one of these intervals.
    """
    null, wave, p = errors[:, :3].transpose(1, 0, 2)
    d = 0.5 / np.asarray(spans)[:, None]
    lo, hi = 1 / p - d, 1 / p + d
    count = np.maximum.reduce([((lo <= f) & (f <= hi)).sum(axis=0) for f in lo])
    improved = np.sum(wave < null, axis=0)
    gain = 1 - wave.sum(axis=0) / null.sum(axis=0)
    return gain, improved, count


def run_one(root, info, data, group, n):
    sid = info["source_id"]
    s = model(data, build=False)
    labels = blocks(s.t)
    draws = [s.z[:, None]]
    draws.extend(draw(s, sid, group, k, n, stage=276) for k in NOISE)
    raw, _ = red_noise(s, np.ones(len(s.t), bool), common(s.data, sid, n), info["grid_day"])
    draws.append(raw)
    y = np.column_stack(draws)
    spans, tests, rows = [], [], []
    for j, part in enumerate(np.array_split(np.unique(labels), 5), 1):
        keep = ~np.isin(labels, part)
        result = retrieve(root, sid, s, keep, y, info["host_mj"], info["parallax_mas"])
        spans.append(float(np.ptp(s.t[keep])))
        tests.append(result)
        a, b, p, e, phase = result[:, 0]
        rows.append(
            dict(
                source_id=sid,
                name=info["name"],
                tier=info["tier"],
                fold=j,
                n_train=int(keep.sum()),
                n_test=int((~keep).sum()),
                train_span=spans[-1],
                day=p,
                ecc=e,
                phase=phase,
                null_error=a,
                wave_error=b,
                gain=a - b,
            )
        )
        print("Forecast", info["name"], j, "%.3f" % p, "%.2f" % (a - b), flush=True)
    score, n_positive, stable = metrics(np.stack(tests), spans)
    entry = dict(
        source_id=sid,
        name=info["name"],
        tier=info["tier"],
        null_error=sum(r["null_error"] for r in rows),
        wave_error=sum(r["wave_error"] for r in rows),
        improvement=score[0],
        n_positive=n_positive[0],
        overlap=stable[0],
    )
    values = {}
    for j, law in enumerate(LAWS):
        sl = slice(1 + j * n, 1 + (j + 1) * n)
        values[law] = np.array([score[sl], n_positive[sl], stable[sl]])
        print(
            "Forecast tail",
            info["name"],
            law,
            (1 + np.sum(score[sl] >= score[0])) / (1 + n),
            "all five",
            int(np.sum(n_positive[sl] == 5)),
            "four matching and all five",
            int(np.sum((n_positive[sl] == 5) & (stable[sl] >= 4))),
            flush=True,
        )
    return rows, entry, values


def combine(results, n):
    entries = [x[1] for x in results]
    keep = np.array([r["tier"] == "benchmark" for r in entries], bool)
    measured = np.array([r["improvement"] for r in entries])
    for law in LAWS:
        trials = np.stack([x[2][law] for x in results])
        scores, positive, stable = trials.transpose(1, 0, 2)
        all_good = positive == 5
        four_match = stable >= 4
        joint = all_good & four_match
        m = scores[keep].max(axis=0)
        rank = paired(measured[keep], scores[keep])[1]
        benchmarks = dict(zip(np.flatnonzero(keep), rank))
        for i, r in enumerate(entries):
            k = int((scores[i] >= measured[i]).sum())
            row = {
                **r,
                "noise": law,
                "n": n,
                "as_large": k,
                "individual_tail": (1 + k) / (1 + n),
                "positive_five": int(all_good[i].sum()),
                "common_four": int(four_match[i].sum()),
                "both": int(joint[i].sum()),
                "median": np.median(scores[i]),
                "p99": np.quantile(scores[i], 0.99, method="higher"),
            }
            if keep[i]:
                row.update(
                    benchmark_tail=(1 + int(np.sum(m >= measured[i]))) / (1 + n),
                    benchmark_rank=benchmarks[i],
                    any_positive_five=int(all_good[keep].any(axis=0).sum()),
                    any_common_four=int(four_match[keep].any(axis=0).sum()),
                    any_both=int(joint[keep].any(axis=0).sum()),
                )
            yield row


def process(root, out, samples, shared, n):
    hosts = table(out, "eccentric")
    hosts = hosts[(hosts.tier == "benchmark") | (hosts.source_id == B16)].copy()
    hosts["first"] = hosts.source_id != WIDE
    jobs = hosts.sort_values(["first", "source_id"]).to_dict("records")
    if len(jobs) != 8:
        raise ValueError("Expected seven benchmarks and one comparison")
    results = [run_one(root, t, samples[t["source_id"]], shared[t["source_id"]], n) for t in jobs]
    folds = pd.DataFrame([r for a, _, _ in results for r in a])
    folds.to_csv(out / "forecast_folds.csv", index=False, float_format="%.10g")
    summary = pd.DataFrame(list(combine(results, n)))
    summary.to_csv(out / "forecast.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--draws", type=int, default=N_NULL)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, groups = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, samples, groups, args.draws)
