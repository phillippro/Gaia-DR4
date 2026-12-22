"""Paired evaluation of GJCC 0.6, GJCC 0.5 and the original OpenOrbit decision.

Adapted from hybrid/evaluation.py with the same thresholds and random seeds.
The injected eccentricity is used only to stratify results after scoring.

No model fitting. Pass only withheld hosts. A detection, a correct period within
5%, and one within 1% are separate outcomes, all over *all* injected signals.
"""
from __future__ import annotations
import os
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
from hashlib import blake2b
import json
from pathlib import Path
import numpy as np
import pandas as pd

NBOOT = 2000
SEED = 271225
METHODS = ("oo", "v5", "v6")
COMPARISONS = (("v6", "oo"), ("v6", "v5"), ("v5", "oo"))
E_BOUNDS = (.3, .6, .8)
METRICS = ("detection", "recovery", "recovery1")
REQUIRED = ("source_id trial pair region positive noise P e G g_bin p_bin m_bin oo "
            "oo_period v5 v5_period v6 v6_period v5_deploy v6_deploy").split()


def _prepare(df):
    missing = set(REQUIRED) - set(df.columns)
    if missing:
        raise ValueError(f"Missing input columns: {sorted(missing)}")
    t = df[REQUIRED].copy()
    if not len(t):
        raise ValueError("No evaluation rows")
    keys = ["source_id", "trial", "pair"]
    for k in keys:
        if pd.api.types.is_float_dtype(t[k]) or not t[k].astype(str).str.fullmatch(r"[0-9]+").all():
            raise ValueError(f"{k} must be provided as exact integers or decimal strings")
        vals = t[k].astype("int64")
        if vals.lt(0).any():
            raise ValueError("IDs must be non-negative signed 64-bit integers")
        t[k] = vals
    for k in ["oo", "positive", "v5_deploy", "v6_deploy"]:
        if not t[k].isin([False, True]).all():
            raise ValueError(f"{k} must contain 0 or 1 only")
        t[k] = t[k].astype(bool)
    if t.duplicated(["source_id", "trial"]).any():
        raise ValueError("Duplicate source_id/trial")
    fields = ["region", "noise", "G", "g_bin", "p_bin", "m_bin"]
    if t[fields].isna().any().any():
        raise ValueError("Missing region, background or bin assignment")
    for k in ["region", "noise"]:
        t[k] = t[k].astype(str)
    if t.groupby("source_id")[["region", "G", "g_bin"]].nunique().gt(1).any().any():
        raise ValueError("Host assigned to different regions or magnitude bins")
    p = t.positive.to_numpy()
    if not p.any() or p.all():
        raise ValueError("Need both positives and controls")
    # The same pair number may be reused across backgrounds.
    keys = ["source_id", "noise", "pair"]
    pair = t.groupby(keys, sort=False)
    if (not pair.size().eq(2).all() or not pair.positive.sum().eq(1).all()
            or pair[["p_bin", "m_bin"]].nunique().gt(1).any().any()):
        raise ValueError("Invalid positive-control matching or unequal pair bins")
    for k in ["v5", "v6", "G", "P", "e"] + [m+"_period" for m in METHODS]:
        t[k] = pd.to_numeric(t[k], errors="raise").astype(float)
    if not np.isfinite(t[["v5", "v6", "G"]].to_numpy()).all():
        raise ValueError("Scores and G must be finite")
    if not np.isfinite(t.P[p]).all() or (t.P[p] <= 0).any():
        raise ValueError("Missing or non-positive true period for an injection")
    ecc = t.e.to_numpy()[p]
    if not np.isfinite(ecc).all() or np.any((ecc < 0) | (ecc >= 1)):
        raise ValueError("Injected eccentricities must be finite and in [0, 1)")
    # Derive the pair-level bin solely from the positive member. A background
    # control has no physical eccentricity even when it carries a bin label.
    paired_e = t.e.where(t.positive).groupby([t[k] for k in keys], sort=False).transform("max")
    t["e_bin"] = np.searchsorted(E_BOUNDS, paired_e.to_numpy(), side="right")
    return t.sort_values(["source_id", "trial"], kind="stable").reset_index(drop=True)


def _key(sid, trial):
    return blake2b(f"{sid}/{trial}".encode("ascii"), digest_size=16,
                   person=b"blind-eval-v1").hexdigest()


class Ranking:
    """Highest score first, ties sorted by the hash of the row identity."""
    def __init__(self, score, y, hashes):
        self.order = np.lexsort((hashes, -score))
        self.rank = np.empty(len(y), dtype=np.int64)
        self.rank[self.order] = np.arange(len(y))
        self.desc = -score[self.order]  # ascending, so searchsorted is available
        self.neg_rank = np.flatnonzero(~y[self.order])
        self.neg_rows = self.order[self.neg_rank]
        self.neg_desc = self.desc[self.neg_rank]

    def cut(self, k):
        """Return the number of ranked rows to admit and a threshold audit."""
        if k < 0 or k > len(self.neg_rank):
            raise ValueError("Budget outside available controls")
        if k == len(self.neg_rank):
            return len(self.rank), -np.inf, 0, 0, -1
        z = self.neg_desc[k]
        left, right = np.searchsorted(self.neg_desc, z), np.searchsorted(self.neg_desc, z, "right")
        nbreak = k - int(left)
        # Equality alone never suffices unless the FP budget splits a tie.
        lim = self.neg_rank[k] if nbreak else np.searchsorted(self.desc, z)
        return int(lim), -float(z), int(right-left), nbreak, int(self.neg_rows[k])

    def boot_limits(self, w, g, budget, nneg):
        """Global rank cut per resample. Repeated copies of a control may tie.
        Extra copies are ordered by copy number *after* the row key. No positive
        shares this key, so its outcome is exact without expanding the sample.
        """
        n = len(self.neg_rank)
        lim = np.full(len(w), len(g), dtype=np.int64)
        top = min(n, 128 + 4*int(budget.max()))
        seq = g[self.neg_rows]
        # Cumulative weights usually need only a short head of the control list.
        # If that is insufficient for one draw, compute its complete prefix.
        for start in range(0, len(w), 32):
            batch = w[start:start+32]
            prefixes = np.cumsum(batch[:, seq[:top]], axis=1, dtype=np.int64)
            for j, pref in enumerate(prefixes):
                i = start + j
                k = budget[i]
                if k == nneg[i]:
                    continue
                if pref[-1] <= k:
                    pref = np.cumsum(w[i, seq], dtype=np.int64)
                ix = np.searchsorted(pref, k, side="right")
                b = self.neg_desc[ix]
                left = np.searchsorted(self.neg_desc, b, side="left")
                # Strict score threshold first. Apply the secondary key only
                # when some controls exactly at the boundary must be admitted.
                strict = int(pref[left-1]) if left else 0
                before = int(pref[ix-1]) if ix else 0
                if not (strict <= before <= k < pref[ix]):
                    raise AssertionError("Inconsistent weighted boundary")
                lim[i] = self.neg_rank[ix] if strict < k else np.searchsorted(self.desc, b)
        return lim


def _check_periods(t):
    y = t.positive.to_numpy()
    valid = {}
    for m in METHODS:
        period = t[m+"_period"].to_numpy()
        err = np.full(len(y), np.inf)
        ok = y & np.isfinite(period) & (period > 0)
        err[ok] = np.abs(period[ok] / t.P.to_numpy()[ok] - 1)
        valid[m] = dict(detection=y, recovery=err < 0.05, recovery1=err < 0.01)
    return valid


def _match(t, hashes):
    y = t.positive.to_numpy()
    choices = {"oo": t.oo.to_numpy()}
    k = int((~y & choices["oo"]).sum())
    rule = {}
    rank = {}
    for m in ["v5", "v6"]:
        rank[m] = Ranking(t[m].to_numpy(), y, hashes)
        lim, cut, tie_n, tie_in, boundary = rank[m].cut(k)
        choices[m] = rank[m].rank < lim
        rule[m] = dict(cut=cut, n_neg_tied=tie_n, n_neg_ties_kept=tie_in,
                       tie_hash=(hashes[boundary].decode("ascii") if isinstance(hashes[boundary],bytes) else str(hashes[boundary])) if tie_in else "")
        if int((~y & choices[m]).sum()) != k:
            raise AssertionError("Unmatched false positives")
    return choices, rule, rank


def _groups(t):
    yield "all", np.arange(len(t))
    for c in ("noise", "region", "g_bin", "p_bin", "m_bin", "e_bin"):
        for label, ix in t.groupby(c, sort=True, observed=True).indices.items():
            yield f"{c}_{label}", ix
    for cs, prefix in [(["p_bin", "m_bin"], "pm"), (["g_bin", "p_bin", "m_bin"], "gpm")]:
        for val, ix in t.groupby(cs, sort=True, observed=True).indices.items():
            yield prefix+"_"+"_".join(map(str, val)), ix


def _summaries(t, valid, protocol, selected, rules, groups):
    y = t.positive.to_numpy()
    sid = t.source_id.to_numpy()
    rows, overlaps = [], []
    for group, ix in groups:
        common = dict(group=group, protocol=protocol)
        pos = y[ix]
        npos = int(pos.sum())
        nneg = len(ix)-npos
        hosts = len(np.unique(sid[ix]))
        for m, take in selected.items():
            v = take[ix]
            tp = int((pos & v).sum())
            fp = int((~pos & v).sum())
            ok = valid[m]["recovery"][ix]
            correct = int((ok & v).sum())
            correct1 = int((valid[m]["recovery1"][ix] & v).sum())
            rows.append(dict(**common, method=m, hosts=hosts, n_pos=npos, n_neg=nneg,
                             fp=fp, tp=tp, correct=correct, correct1=correct1,
                             fpr=fp/nneg, detection=tp/npos, recovery=correct/npos,
                             recovery1=correct1/npos, purity_P=correct/tp if tp else np.nan,
                             unfiltered_match=int(ok.sum()), **rules.get(m, {})))
        # Exact Venn cells. Count only positives for period/detection and
        # controls for fpr, so even the "none" mask has a clear denominator.
        for metric in (*METRICS, "fpr"):
            bits = np.zeros(len(ix), dtype=np.int8)
            for j, m in enumerate(METHODS):
                hit = selected[m][ix].copy()
                if metric != "fpr":
                    hit &= valid[m][metric][ix]
                bits |= hit.astype(np.int8) << j
            counts = np.bincount(bits[~pos if metric == "fpr" else pos], minlength=8)
            for code, count in enumerate(counts):
                overlaps.append(dict(**common, metric=metric, n=int(count),
                    **{m: (code >> j) & 1 for j,m in enumerate(METHODS)}))
    return rows, overlaps


def _bootstrap(t, cluster, seed, valid, ranks, deployed, base, reps=NBOOT):
    labels, g = np.unique(t[cluster].to_numpy(), return_inverse=True)
    ng = len(labels)
    g = g.ravel()
    gen = np.random.default_rng(seed)
    # Multinomial weights draw the same hosts and all their trials for every
    # method. Host resampling retains both backgrounds for each orbit.
    w = gen.multinomial(ng, np.full(ng, 1/float(ng)), reps).astype(np.int32)
    indices = np.argsort(g, kind="stable")
    chunks = np.split(indices, np.flatnonzero(np.diff(g[indices]))+1)
    def count(mask):
        return w @ np.bincount(g[mask], minlength=ng)
    y = t.positive.to_numpy()
    npos, nneg = count(y), count(~y)
    budget = count(deployed["oo"] & ~y)
    intervals = []
    for protocol in ["matched", "deploy"]:
        draws = {}
        for m in METHODS:
            if m == "oo" or protocol == "deploy":
                draws[m] = {metric: count(deployed[m] & valid[m][metric]) / npos
                            for metric in METRICS}
                draws[m]["fpr"] = count(deployed[m] & ~y) / nneg
                continue
            rank = ranks[m]
            lim = rank.boot_limits(w, g, budget, nneg)
            draws[m] = {"fpr": budget/nneg}
            for metric in METRICS:
                total = np.zeros(reps, dtype=np.int64)
                eligible = valid[m][metric]
                for j, ix in enumerate(chunks):
                    a = rank.rank[ix[eligible[ix]]]
                    if len(a):
                        total += w[:, j]*np.searchsorted(np.sort(a), lim, side="left")
                draws[m][metric] = total / npos
        for metric in (*METRICS, "fpr"):
            measurements = {m: draws[m][metric] for m in METHODS}
            estimates = {m:base[protocol,m][metric] for m in METHODS}
            for a,b in COMPARISONS:
                measurements[a+"-"+b] = measurements[a]-measurements[b]
                estimates[a+"-"+b] = estimates[a]-estimates[b]
            for comparison, v in measurements.items():
                q = np.quantile(v, [.025, .5, .975])
                intervals.append(dict(protocol=protocol, cluster=cluster, n_clusters=ng,
                    metric=metric, comparison=comparison, estimate=estimates[comparison],
                    lo=q[0], median=q[1], hi=q[2], n_boot=reps, seed=seed,
                    zero_budget_draws=int((budget==0).sum())))
    return intervals


def evaluate(df, outdir):
    """Evaluate the withheld sample and write the report tables. No training."""
    t = _prepare(df)
    hashes = np.array([_key(a,b) for a,b in zip(t.source_id,t.trial)],dtype="S32")
    if np.unique(hashes).size != len(t):
        raise ValueError("Non-unique row hash")
    valid = _check_periods(t)
    matched, rules, ranks = _match(t, hashes)
    deployed = {"oo": t.oo.to_numpy(), "v5": t.v5_deploy.to_numpy(), "v6": t.v6_deploy.to_numpy()}
    rows, overlap = [], []
    decisions = t[["source_id","trial","pair","region","positive","noise"]].copy()
    groups = list(_groups(t))
    for tag, choices, rule in [("matched", matched, rules), ("deploy", deployed, {})]:
        group_rows, masks = _summaries(t,valid,tag,choices,rule,groups)
        rows.extend(group_rows)
        overlap.extend(masks)
        for m in METHODS:
            decisions[tag+"_"+m] = choices[m]
            decisions[tag+"_"+m+"_correct"] = choices[m] & valid[m]["recovery"]
            decisions[tag+"_"+m+"_correct1"] = choices[m] & valid[m]["recovery1"]
    within = {m:np.zeros(len(t), dtype=bool) for m in METHODS}
    for noise, ix in t.groupby("noise", sort=True).indices.items():
        local = t.iloc[ix]
        selected, rule, _ = _match(local, hashes[ix])
        for m in METHODS:
            within[m][ix] = selected[m]
        group_rows,masks = _summaries(t,valid,"within",within,rule,[("noise_"+noise, ix)])
        rows.extend(group_rows)
        overlap.extend(masks)
    for m in METHODS:
        decisions["within_"+m] = within[m]
    del local,_,groups
    base = {(r["protocol"],r["method"]):r for r in rows if r["group"]=="all"}
    intervals = []
    for cluster, seed in [("region",SEED),("source_id",SEED+1)]:
        intervals.extend(_bootstrap(t,cluster,seed,valid,ranks,deployed,base))
    results = dict(summary=pd.DataFrame(rows),overlap=pd.DataFrame(overlap),
                   intervals=pd.DataFrame(intervals),decisions=decisions)
    output = Path(outdir)
    output.mkdir(parents=True, exist_ok=True)
    for name,table in results.items():
        if name == "decisions":
            table.to_parquet(output/(name+".parquet"),index=False,compression="zstd")
        else:
            table.to_csv(output/(name+".csv"),index=False)
    meta = dict(n_rows=len(t),n_hosts=t.source_id.nunique(),regions=sorted(t.region.unique()),
                n_positive=int(t.positive.sum()),n_negative=int((~t.positive).sum()),
                bootstrap_draws=NBOOT,region_seed=SEED,host_seed=SEED+1,
                digest="BLAKE2b, digest_size=16, person=blind-eval-v1, source_id/trial ASCII",
                tolerances=[.05,.01], methods=list(METHODS),
                eccentricity_edges=[0.,*E_BOUNDS,1.], eccentricity_right_closed=False)
    (output/"evaluation.json").write_text(json.dumps(meta,indent=2)+"\n")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    tables = evaluate(pd.read_parquet(args.input),args.output)
    show = tables["summary"]
    print(show[show.group=="all"][["protocol","method","fp","tp","correct","correct1",
        "fpr","detection","recovery","recovery1"]].to_string(index=False))
