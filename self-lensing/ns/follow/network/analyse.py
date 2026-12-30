"""Predetermined and RV-reordered calendars. Never choose dates using sky or flux realizations."""

from pathlib import Path
import pandas as pd
import numpy as np
from campaign import D, INSTR, bank_for, TESTS
import argparse
from multiprocessing import Pool

CACHE = Path("cache")


def load(tag, mode, drop=()):
    pairs = np.load(CACHE / f"{tag}_{mode}_ids.npy")
    data = {}
    for cy, i in pairs:
        if i in drop or cy == 62:
            continue
        cy = int(cy)
        i = int(i)
        name = f"{tag}_{mode}_{cy}_{i}"
        s = np.load(CACHE / (name + "_stat.npy"))
        if mode not in ("base", "noRV") and (mode != "extraRS" or i != 1):
            s[:, 0] = np.load(CACHE / f"{tag}_base_{cy}_{i}_stat.npy")[:, 0]
        y = np.load(CACHE / (name + ".npy"))
        # Number of requested instrument windows, delivered instrument windows,
        # requested hours, delivered hours, and relative event time.
        h = s[:, [0, 1, 2, 4, 3, 5]].copy()
        h[:, 3:5] /= 60
        if cy in data:
            data[cy][0][:, :5] += h[:, :5]
            data[cy][1][:] += y
        else:
            data[cy] = (h, y)
    return data


def cluster(x):
    mu = x.mean()
    se = x.mean(axis=1).std(ddof=1) / np.sqrt(len(x))
    return mu, se


def estimate(tag, mode, data, dynamic=False, drop=(), large=False):
    bank = bank_for(tag, mode)
    d = np.load("network_draws_" + tag + ".npz")
    n = len(next(iter(data.values()))[0])
    J = np.arange(n)
    E = len(data)
    K = len(bank)
    truth = d["duration"][:n]
    factor = 7000 / d["peak"][:n] if large else np.ones(n)
    names = np.array(sorted(data))
    h = np.stack([data[c][0] for c in names], axis=1)
    w = h[:, :, 0]
    # No flux, weather outcome or injected signal enters the observing order.
    fixed = np.argsort(-w.mean(0), kind="stable")
    order = (
        np.argsort(-w, axis=1, kind="stable")
        if dynamic
        else np.broadcast_to(fixed, (n, E))
    )
    plan = names[fixed]
    if dynamic:
        Y = np.stack([data[c][1] for c in names], axis=1)
    cal = np.full((n, 2), -100.0)
    val = cal.copy()
    info = np.zeros((n, K), np.float32)
    num = np.zeros((n, 4, K), np.float32)
    sig = np.zeros_like(info)
    votes = np.zeros((n, 2, K), np.int16)
    support = np.zeros_like(votes)
    coverage = np.zeros((n, K), np.int16)
    budget = np.zeros((n, 6))
    snapshots = []
    for x in range(E):
        g = order[:, x]
        z = h[J, g]
        y = Y[J, g] if dynamic else data[plan[x]][1]
        a = y[:, 0]
        v = y[:, 1] * factor[:, None]
        eps = y[:, 2:]
        info += a
        num += eps
        sig += v
        scale = np.sqrt(np.maximum(1e-7, info))
        joint = num / scale[:, None, :]
        # Both sets of null maxima include the scan over timing, width and all budgets.
        cal = np.maximum(cal, joint[:, :2].max(2))
        vn = joint[:, 2:].max(2)
        val = np.maximum(val, vn)
        trueoff = np.abs(z[:, 5, None] - bank[None, :, 0])
        matched = (
            (trueoff <= 30)
            & (trueoff <= np.maximum(truth[:, None], bank[None, :, 1]) * 0.5)
            & (v > 0)
            & (a > 1e-7)
        )
        coverage += matched
        separate = (eps[:, 2:] + v[:, None, :]) / np.sqrt(np.maximum(a, 1e-7))[
            :, None, :
        ]
        corroborate = (separate >= 2) & (a[:, None, :] > 1e-7)
        votes += corroborate
        support += corroborate & matched[:, None, :]
        inj = joint[:, 2:] + (sig / scale)[:, None, :]
        best = inj.argmax(2)
        ii = J[:, None], np.arange(2)[None, :], best
        used = a.max(1) > 1e-7
        budget[:, :4] += z[:, 1:5]
        budget[:, 4] += used
        budget[:, 5] += z[:, 1] > 0
        snapshots.append(
            (
                inj[ii],
                coverage[J[:, None], best] >= 1,
                support[ii] >= 2,
                votes[ii] >= 2,
                budget.mean(0),
                vn,
                val.copy(),
                (sig / scale).max(1).mean(),
            )
        )
    thr = np.quantile(cal, 0.9975, method="higher")
    assert thr > 2
    pval, sv = cluster(val > thr)
    family = "adaptive" if dynamic else "fixed"
    label = "-".join(INSTR[i] for i in drop) or "none"
    results = []
    for k, (best, compatible, twice, voted, bud, vn, vm, signal) in enumerate(
        snapshots, 1
    ):
        raw = best > thr
        hit = raw & compatible
        repeat = raw & twice
        r, s = cluster(repeat)
        power, se = cluster(hit)
        row = dict(
            target=tag,
            mode=mode,
            signal="7000ppm" if large else "physical",
            order=family,
            omit=label,
            budget=k,
            new_cycle="" if dynamic else plan[k - 1],
            n_orbits=n,
            n_inj=n * 2,
            cut=thr,
            global_null_fpr=pval,
            se_null=sv,
            prefix_null_fpr=(vn > thr).mean(),
            peak_null_fpr=(vm > thr).mean(),
            p_any_raw=raw.mean(),
            p_timed=power,
            se_timed=se,
            p_raw_two=(raw & voted).mean(),
            p_repeat=r,
            se_repeat=s,
            lo95=max(0, r - 1.96 * s),
            hi95=min(1, r + 1.96 * s),
            n_repeat=repeat.sum(),
            p_repeat_unconditional=r * 0.23055095356 if tag == "N" else np.nan,
            avg_unit_requests=bud[0],
            avg_unit_open=bud[1],
            avg_unit_hours=bud[2],
            avg_open_hours=bud[3],
            avg_informative_cycles=bud[4],
            avg_requested_cycles=bud[5],
            mean_best_signal_snr=signal,
        )
        results.append(row)
    return results


def task(args):
    tag, mode, drop = args
    data = load(tag, mode, drop)
    res = estimate(tag, mode, data, drop=drop)
    if not drop and mode not in ["noRV"]:
        res += estimate(tag, mode, data, dynamic=True)
    if (
        tag == "S"
        and not drop
        and mode in ["base", "noRV", "poor", "excellent", "clear", "quadratic"]
    ):
        res += estimate(tag, mode, data, large=True)
    print(
        tag,
        mode,
        drop,
        "final",
        round(res[len(data) - 1]["p_repeat"], 4),
        "fpr",
        res[0]["global_null_fpr"],
        flush=True,
    )
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="recovery.csv")
    p.add_argument("--modes", nargs="+", default=list(TESTS))
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--ablate", action="store_true")
    args = p.parse_args()
    tasks = [(tag, test, ()) for test in args.modes for tag in "NS"]
    if args.ablate:
        tasks += [("N" if i < 4 else "S", "base", (i,)) for i in range(7)]
        tasks += [
            ("N", "base", (1, 2, 3)),
            ("N", "base", (0, 1)),
            ("S", "base", (4, 5)),
            ("S", "base", (4, 6)),
        ]
    with Pool(args.jobs) as pool:
        out = pool.map(task, tasks, chunksize=1)
    pd.DataFrame([z for g in out for z in g]).to_csv(
        D / args.out, index=False, float_format="%.10g"
    )
