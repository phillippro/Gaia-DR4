"""Balance the number and sizes of withheld groups for the two stronger systems."""
import numpy as np
from observations import b, OUT, read
from predict import flexible, observed, groups
from comparison import BENCH


def subset(d, rng, counts):
    G = d["group"]
    candidates = [np.flatnonzero(G == k) for k in np.unique(G)]
    ix = []
    for n in sorted(counts, reverse=True):
        valid = [j for j, c in enumerate(candidates) if len(c) >= n]
        if not valid:
            raise ValueError("not enough groups")
        idx = candidates.pop(rng.choice(valid))
        # Retain neighbours so gaps opened by thinning cannot split a fold.
        first = rng.integers(len(idx) - n + 1)
        ix.extend(idx[first : first + n])
    chosen = {k: v[np.sort(ix)] for k, v in d.items()}
    chosen["group"] = groups(chosen)
    if sorted(np.unique(chosen["group"], return_counts=True)[1]) != sorted(counts):
        raise ValueError("subsampling split a group")
    return chosen


def run(repeats=32):
    allrows = read("comparison_transits.tsv")
    target = observed()
    counts = np.unique(target["group"], return_counts=True)[1]
    rng = np.random.default_rng(991)
    table = []
    for sid, (name, p, e) in BENCH.items():
        rows = [r for r in allrows if r["source_id"] == sid]
        d = {
            k: np.array([r[k] for r in rows], dtype=str if k.endswith("_id") else float)
            for k in rows[0]
        }
        for j in range(repeats):
            sub = subset(d, rng, counts)
            base, trial, wrong = flexible(
                sub,
                ("gaia",),
                periods=(p, p * (963 / 821 if p < 900 else 821 / 963)),
                e=e,
                write=False,
            )
            table.append(
                dict(
                    star=name,
                    subset=j,
                    transits=len(sub["t"]),
                    groups=max(sub["group"]),
                    base=base["test_rms"],
                    literature=trial["test_rms"],
                    shifted=wrong["test_rms"],
                )
            )
            if (j + 1) % 8 == 0:
                print(name, j + 1, flush=True)
                b.write_table(OUT / "matched_stars.tsv", table)
    b.write_table(OUT / "matched_stars.tsv", table)


if __name__ == "__main__":
    run()
