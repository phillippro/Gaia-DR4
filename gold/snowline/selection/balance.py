"""How sensitive are the predicted modes to weighting already-detected hosts?"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import OUTPUT, GROUPS, observed, log_radius, require, write
from drift import fit
from model import selected, Response, LAW
from peaks import density

LAWS = (
    "flat",
    "period_1400_x2",
    "radius_x2",
    "linear_x2",
    "linear_x5",
    "linear_peak_only",
    "flat_joint",
    "linear_x2_joint",
)


def index(obs, d):
    pos = pd.Index(obs.star).get_indexer(d.star)
    require(
        (pos >= 0).all() and np.array_equal(obs.source_id.to_numpy()[pos], d.source_id),
        "Star identity mismatch",
    )
    return pos


def info(obs, d, pos, weights):
    out = obs[
        ["star", "source_id", "group", "host_msun", "distance_pc", "sensitivity", "days"]
    ].copy()
    out["accepted"] = np.bincount(pos, minlength=len(out))
    out["donor_id"] = obs.donor_id
    below = d.period_days.to_numpy() < obs.days.to_numpy()[pos]
    for name, w in weights.items():
        tot = np.bincount(pos, w, minlength=len(out))
        sq = np.bincount(pos, w * w, minlength=len(out))
        a = np.bincount(pos, w * below, minlength=len(out))
        out["ess_" + name] = np.divide(tot ** 2, sq, out=np.zeros_like(tot), where=sq > 0)
        out["rank_" + name] = np.divide(a, tot, out=np.full_like(tot, np.nan), where=tot > 0)
    out["enough"] = out[["ess_flat", "ess_linear_x2", "ess_linear_x5"]].min(1).ge(5)
    return out


def quotas(obs, level):
    if level == "host":
        return np.arange(len(obs))
    # Rank within the actual host list, using pre-fit sensitivity alone.
    code = np.zeros(len(obs), dtype=int)
    for k, g in enumerate(GROUPS):
        where = np.flatnonzero(obs.group.eq(g))
        j = where[np.argsort(obs.sensitivity.to_numpy()[where], kind="stable")]
        for q, part in enumerate(np.array_split(j, int(level))):
            code[part] = int(level) * k + q
    return code


def normalize(obs, pos, level, w):
    a = quotas(obs, level)
    n = np.bincount(a)
    tot = np.bincount(a[pos], w, minlength=len(n))
    require((tot[n > 0] > 0).all(), "Zero response in an observing stratum")
    w = w * n[a[pos]] / tot[a[pos]]
    require(np.allclose(np.bincount(a[pos], w), n), "Missed quota")
    return w


def metrics(x, p, m, w):
    host = x.host_msun.to_numpy()
    ab, v = fit(np.log10(host), log_radius(p, host, m) + np.log10(2.7), w)
    rec = dict(alpha=ab[0], centre_au=10 ** ab[1], effective=w.sum() ** 2 / np.dot(w, w))
    for group in GROUPS:
        k = x.group.eq(group).to_numpy()
        u, y = density(p[k], w[k])
        rec["mode_" + group] = u[np.argmax(y)]
        rec["mean_logP_" + group] = np.average(np.log10(p[k]), weights=w[k])
    rec["ratio"] = rec["mode_high"] / rec["mode_low"]
    rec["logP_shift"] = rec["mean_logP_high"] - rec["mean_logP_low"]
    return rec


def run(obs, d, out):
    d = d.reset_index(drop=True)
    pos = index(obs, d)
    resp = Response(d, 6)
    weights = {k: resp.weight(LAW[k]) for k in LAWS}
    h = info(obs, d, pos, weights)
    write(h, "host_support", out)
    counts = []
    result = []
    for label, keep in [
        ("all", np.ones(len(h), bool)),
        ("any", h.accepted.gt(0).to_numpy()),
        ("supported", h.enough.to_numpy()),
    ]:
        x = obs[keep].reset_index(drop=True)
        sub = keep[pos]
        v = d[sub].reset_index(drop=True)
        j = index(x, v)
        row = metrics(x, x.days.to_numpy(), x.mass_mj.to_numpy(), np.ones(len(x)))
        result.append(dict(sample=label, n=len(x), level="observed", law="observed", **row))
        for group in GROUPS:
            q = h[keep & h.group.eq(group)]
            rec = dict(
                sample=label,
                group=group,
                n=len(q),
                none=int(q.accepted.eq(0).sum()),
                min_detected=q.accepted.min(),
                median_detected=q.accepted.median(),
                median_ess=q.ess_flat.median(),
            )
            for name in LAWS:
                rec[name + "_mean_rank"] = q["rank_" + name].mean()
            counts.append(rec)
        for level in [1, 2, 4, 8] + (["host"] if label != "all" else []):
            for name, w in weights.items():
                q = normalize(x, j, level, w[sub])
                pred = metrics(v, v.period_days.to_numpy(), v.fit_mj.to_numpy(), q)
                result.append(dict(sample=label, n=len(x), level=str(level), law=name, **pred))
    write(counts, "host_coverage", out)
    write(result, "host_weighting", out)
    print(
        pd.DataFrame(counts)[
            ["sample", "group", "n", "none", "median_ess", "flat_mean_rank", "linear_x2_mean_rank"]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    run(observed(), selected("target", split=True), args.out)
