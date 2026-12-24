"""Refit the target leaving out one training star and varying the light ratio.

Compute predictive scores at each reduction. Summaries over calibration
draws are descriptive, never posterior probabilities or discovery odds.
"""
from collections import Counter
import numpy as np
from observations import OUT, b, read, controls
from profiles import train, fit
from reduce import Q, mask_size, control_cells
from injection import Experiment
from diagnostics import corrected
from predict import orbits, design, scores, pool, PERIODS, SEEDS


def light_distribution(d, draws=10000):
    separate = [
        (float(r["bjd"]), float(r["ratio"]))
        for r in read("unused_ratios.tsv")
        if min(abs(float(r["bjd"]) - d["bjd_tcb"])) > 4
    ]
    t, q = np.array(sorted(separate)).T
    g = np.cumsum(np.r_[True, np.diff(t) > 4])
    blocks = [q[g == k] for k in np.unique(g)]
    rng = np.random.default_rng(82736)
    choices = rng.integers(len(blocks), size=(draws, len(blocks)))
    count = Counter(
        round(float(np.median(np.concatenate([blocks[j] for j in row]))), 7) for row in choices
    )
    print(len(q), "transits", len(blocks), "groups", dict(sorted(count.items())), flush=True)
    return count


def profiles(ex, c, train_ids, omit):
    in_train = np.isin(c["sid"], [sid for sid in train_ids if sid != omit])
    template = {}
    single = np.empty((len(ex.base), 6))
    for m in (6, 12):
        choose = in_train & mask_size(c, m)
        ps = train(c["Z"][choose, :, :m], c["cx"][choose])
        template[f"train{m}"] = ps
        jj = mask_size(ex.d, m)
        single[jj] = fit(ex.d["Z"][jj, :, :m], ex.d["cx"][jj], ps=ps)[0]
    return template, dict(emp_single=single)


def evaluate(d, bank, signals):
    G = d["group"]
    X = design(d)
    Y = np.array(signals).T
    summary = []
    for per in PERIODS:
        results = [scores(X, np.eye(len(G)), G, Y, s) for s in bank[per]]
        table, _, _ = pool(results, G, range(len(signals)), dict(P=per))
        summary.append(table)
    for a, c in zip(*summary):
        yield dict(
            reference=a["null_rms"],
            rms_821=a["prediction_rms"],
            rms_963=c["prediction_rms"],
            score_821_963=a["sum_log_score"] - c["sum_log_score"],
            lnR_821_963=a["lnR"] - c["lnR"],
            min_fold_ess=min(a["min_ess"], c["min_ess"]),
        )


def run():
    ex = Experiment()
    d = ex.real
    distribution = light_distribution(d)
    stars = [r["source_id"] for r in controls() if r["role"] == "train"]
    bank = {p: [orbits(d, "trend", p, seed)[0] for seed in SEEDS] for p in PERIODS}
    out = []
    c = control_cells()
    for sid in ["none"] + stars:
        if sid == "none":
            templates, params = ex.templates, ex.params
            ratios = sorted(set(distribution) | {Q, 0.05, 0.06125, 0.07})
        else:
            templates, params = profiles(ex, c, stars, sid)
            ratios = [0.05, Q, 0.06125, 0.07]
        signals = [ex.bin(corrected(ex.d, templates, params, q, "catalogue")) for q in ratios]
        if sid == "none":
            np.testing.assert_allclose(signals[ratios.index(Q)], d["empirical"], rtol=0, atol=2e-7)
        for q, item in zip(ratios, evaluate(d, bank, signals)):
            out.append(
                dict(omitted=sid, q=q, frequency=distribution[q] if sid == "none" else None, **item)
            )
        print(
            sid,
            [
                (r["q"], round(r["reference"], 4), round(r["score_821_963"], 3))
                for r in out
                if r["omitted"] == sid
            ],
            flush=True,
        )
        b.write_table(OUT / "calibration.tsv", out)


if __name__ == "__main__":
    run()
