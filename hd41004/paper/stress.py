"""Additional checks prompted by the control stars, target calibration and orbit fits."""
import numpy as np
from observations import b, OUT, CACHE, read
from predict import (
    design,
    groups,
    covariance,
    scores,
    pool,
    orbits,
    projected,
    PERIODS,
    SEEDS,
)
from diagnostics import corrected
from injection import Experiment


def observed_variants(ex):
    d = ex.real.copy()
    r = read("alternatives.tsv")
    if list(d["transit_id"]) != [row["transit_id"] for row in r]:
        raise ValueError("transit alignment")
    for k in ("common_gates", "no_af1", "soar", "refit_q"):
        d[k] = np.array([float(row[k] or "nan") for row in r])
    np.testing.assert_allclose(d["refit_q"], d["empirical"], atol=1e-6, rtol=0)
    for q in (0.05, 0.06, 0.065, 0.07):
        d[f"q{int(round(q*1000))}"] = ex.bin(
            corrected(ex.d, ex.templates, ex.params, q, "catalogue")
        )
    spare = read("unused_ratios.tsv")
    distant = [float(r["ratio"]) for r in spare if min(abs(d["bjd_tcb"] - float(r["bjd"]))) > 4.0]
    qtime = np.median(distant)
    b.save_json(
        OUT / "disjoint_q.json", dict(n_used=len(distant), nearest_cut_days=4.0, ratio=qtime)
    )
    d["disjoint_q"] = ex.bin(corrected(ex.d, ex.templates, ex.params, qtime, "catalogue"))
    return d


def phase_band(d, period, seed, width=40):
    a = np.load(CACHE / f"rv_trend_0_{seed}.npy")
    a = a[abs(a[:, 0] - period) <= width]
    rng = np.random.default_rng(700 + period + seed)
    rv = a[rng.choice(len(a), size=16384)]
    ci = rng.uniform(-1, 1, len(rv))
    node = rng.uniform(0, b.TAU, len(rv))
    al = projected(rv, ci, node, d["bjd_tcb"], d["h"])[0]
    return np.vstack([al, -al]), len(a)


def review(ex, results, folds, checks):
    d = observed_variants(ex)
    jac = np.load(CACHE / "response.npy")
    all_rows = np.ones(len(d["h"]), bool)
    keep = np.isfinite(d["common_gates"])
    for period in PERIODS:
        bank = [orbits(d, "trend", period, seed, repeats=1) for seed in SEEDS]
        variants = [
            (
                "light",
                ("empirical", "q50", "q60", "q65", "q70", "disjoint_q", "no_af1", "soar"),
                all_rows,
            ),
            ("gates", ("empirical", "common_gates"), keep),
            ("proxy", ("empirical",), all_rows),
            ("geometric", ("empirical",), all_rows),
            ("band40", ("empirical", "gaia"), all_rows),
            ("long_groups", ("empirical", "gaia"), all_rows),
        ]
        for name, methods, I in variants:
            G = groups(d, 30 if name == "long_groups" else 4)[I]
            C = covariance(G, 0.0)
            X = design(d)[I]
            Y = np.column_stack([d[k] for k in methods])[I]
            modes = []
            for seed, (al, ac, amp) in zip(SEEDS, bank):
                if name in ("proxy", "geometric"):
                    al = ex.linear(al, ac, jac[0, :, 0 if name == "proxy" else 1])
                if name == "band40":
                    al, n = phase_band(d, period, seed)
                    print("band", period, seed, n, flush=True)
                modes.append(scores(X, C, G, Y, al[:, I]))
            a, c, e = pool(modes, G, methods, dict(case=name, P=period, transits=int(sum(I))))
            results.extend(a)
            folds.extend(c)
            checks.extend(e)
        print("finished", period, flush=True)


def summarize():
    table = read("scores.tsv")
    detail = read("group_scores.tsv")

    def select(rows, k):
        return [
            r
            for r in rows
            if r["rv"] == "trend"
            and r["design"] == "standard"
            and float(r["rho"]) == 0
            and int(r["days"]) == 4
            and r["method"] == k
        ]

    t = select(table, "empirical")
    model = {r["P"]: float(r["lnR"]) for r in t}
    obs = {r["group"]: r for r in select(detail, "gaia") if r["P"] == "821"}
    records = []
    for k in obs:
        tag = {r["P"]: r for r in select(detail, "empirical") if r["group"] == k}
        diff = float(tag["821"]["log_score"]) - float(tag["963"]["log_score"])
        records.append(
            dict(
                group=k,
                n=obs[k]["n"],
                sse_gaia=obs[k]["ref_sse"],
                sse_emp=tag["821"]["ref_sse"],
                sse_821=tag["821"]["pred_sse"],
                sse_963=tag["963"]["pred_sse"],
                delta_pred_821_963=diff,
                delta_train_821_963=model["821"] - model["963"] - diff,
            )
        )
    b.write_table(OUT / "influence.tsv", records)
    # Descriptive paired uncertainty. Resample the observed fold errors, leaving
    # training predictions fixed. This ignores dependence between training sets.
    g = np.array(
        [[float(r[k]) for k in ("n", "sse_gaia", "sse_emp", "sse_821", "sse_963")] for r in records]
    )
    names = ("gaia", "emp", "821", "963")
    sim = g[np.random.default_rng(2412).integers(len(g), size=(20000, len(g)))].sum(axis=1)
    rms = np.sqrt(sim[:, 1:] / sim[:, :1])
    rows = []
    for x, y in ((0, 1), (1, 2), (1, 3), (3, 2)):
        diff = rms[:, x] - rms[:, y]
        rows.append(
            dict(
                first=names[x],
                second=names[y],
                groups=len(g),
                n_improved=int(sum(g[:, x + 1] > g[:, y + 1])),
                diff_025=np.percentile(diff, 2.5),
                diff_50=np.median(diff),
                diff_975=np.percentile(diff, 97.5),
            )
        )
    b.write_table(OUT / "fold_resampling.tsv", rows)


def run():
    ex = Experiment()
    a, c, e = [], [], []
    review(ex, a, c, e)
    b.write_table(OUT / "sensitivity.tsv", a)
    b.write_table(OUT / "sensitivity_groups.tsv", c)
    b.write_table(OUT / "sensitivity_checks.tsv", e)
    if (OUT / "scores.tsv").exists():
        summarize()


if __name__ == "__main__":
    run()
