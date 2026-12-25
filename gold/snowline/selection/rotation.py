"""Measure finite-response variability by exchanging three disjoint pairs of blocks."""
import argparse
from itertools import permutations
from pathlib import Path
import time


from audit import OUTPUT, write, require
from model import selected, observed_counts, NULL_LAWS, SIGNALS
from power import Search, Response, divide, critical, evaluate

LAWS = NULL_LAWS + SIGNALS


def rotate(d, rep):
    # Reuse each response for its six possible roles. The permutations are
    # paired sensitivity checks, not six independent replications.
    y = observed_counts(True)
    totals = y.sum(axis=1)
    pieces = divide(d, "block")
    require([s.block.nunique() for s in pieces] == [2, 2, 2], "Need three pairs of blocks")
    trials = [Response(s, 6) for s in pieces]
    engines = [Search(r) for r in trials]
    scores = []
    details = []
    for t, c, v in permutations(range(3)):
        search = engines[t]
        # Use common random numbers within every split comparison.
        threshold, _ = critical(search, trials[c], totals, rep, 2612231401, "standard")
        fit, best, _ = search.observed(y)
        code = "".join("ABC"[i] for i in (t, c, v))
        row = dict(
            split=code,
            replicates=rep,
            best=best.family,
            deviance=fit["deviance"][0],
            critical=threshold["linear"],
            observed=fit["linear"][0],
        )
        p = []
        for i, law in enumerate(LAWS):
            r = evaluate(search, trials[v], law, totals, rep, [2612231401, 2, i], threshold)
            r.update(split=code)
            details.append(r)
            if law in NULL_LAWS:
                p.append(r["linear_rate"])
            if law.name in [
                "flat",
                "period_1400_x2",
                "linear_x2",
                "linear_x5",
                "linear_x9",
                "linear_peak_only",
            ]:
                row[law.name] = r["linear_rate"]
        row["worst_null"] = max(p)
        scores.append(row)
        print(
            code,
            best.family,
            "weak",
            round(row["linear_x2"], 3),
            "strong",
            round(row["linear_x5"], 3),
            "largest null rate",
            round(max(p), 3),
            flush=True,
        )
    return scores, details


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    args = p.parse_args()
    start = time.time()
    a, b = rotate(selected("target", split=True), args.rep)
    write(a, "fold_rotation", args.out)
    write(b, "fold_rotation_detail", args.out)
    print("Elapsed seconds", round(time.time() - start, 2))
