"""Compare missions at the same ephemerides with physical amplitudes, at unadjusted local thresholds."""

import numpy as np
import pandas as pd

from orbit import C6, base, duration, samples
from search import Pool, jobs, simulate
from signals import Series


def compare(row):
    sid = row.source_id
    result = []
    rng = np.random.default_rng(56900 + sid % 2147483647)
    x = samples(row, int(row.n_draw))
    x = x[(x[:, 2] < 1) & (x[:, 4] > 0)]
    if not len(x):
        return []
    d = Series(sid, np.median(duration(x)) * 24, row.P)
    if not d.nc or not d.ng:
        return []
    gh, th = d.hits(x)
    group = x[gh | th]
    if len(group) < 2:
        return []
    y = rng.permutation(group)
    l = min(96, max(1, (len(y) + 1) // 2))
    bank = y[:l]
    trial = y[l : l + 192]
    for mode in ["G", "T", "GT"]:
        data = Series(sid, np.median(duration(x)) * 24, row.P)
        if mode == "G":
            data.epochs = data.epochs[:1]
            data.tess = []
        if mode == "T":
            data.ng = 0
            data.epochs = data.epochs[1:]
        # G and T vectors retain fixed column indices. Suppressed survey receives zero weights.
        if mode == "T":
            # The TESS slices start after the G data. Do not renumber the slices.
            data.s[: d.ng] = 1.0e30
        res = simulate(
            data, bank, trial, np.random.default_rng(1826 + sid % 2147483647), N=499
        )
        result.append(
            {
                "source_id": sid,
                "origin": row.origin,
                "mode": mode,
                "n": len(trial),
                "n_G": int(gh.sum()),
                "n_T": int(th.sum()),
                "n_GT": int((gh & th).sum()),
                "recover": res["rec_phys"],
                "repeat": res["repeat_phys"],
                "null": res["rec_null"],
                "ideal": res["ideal"],
            }
        )
    return result


if __name__ == "__main__":
    work = [
        x
        for x in jobs()
        if x.origin not in ("fixed", "C5") and not x.alternate and x.source_id != C6
    ]
    with Pool(4) as p:
        rows = [r for group in p.map(compare, work, chunksize=2) for r in group]
    pd.DataFrame(rows).to_csv(base / "results/by_mission.csv", index=False)
    print(pd.DataFrame(rows).groupby("mode")[["n", "recover", "repeat", "null"]].sum())
