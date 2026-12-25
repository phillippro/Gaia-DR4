"""Recheck the HD 72659 forecast with larger independent random streams.

This is a numerical sensitivity analysis. The likelihood, priors, data,
pilot ensembles and two dates are unchanged.
"""
import argparse
from pathlib import Path
import numpy as np

from five_model import HOST, INPUT, OUT
from bridge import combine, HD
from forecast_check import experiment, variants
from forecast_rv import get_draws
from mass_scale import membership, cuts
from posterior import write

TAG = "gaps"
FIRST = 4
N = 16384


def summarize(cases):
    """Compute probabilities for the orbits used to evaluate forecast loss."""
    p = np.vstack(cases)
    group = np.repeat(np.arange(len(cases)), [len(a) for a in cases])
    mass = membership(cuts(p), *HOST[HD], False)[1]
    for key, weight in variants(HD, TAG, p).items():
        for i in range(-1, len(cases)):
            for kind in ("pooled",) if i == -1 else ("run", "omit", "predict"):
                test = np.ones(len(p), dtype=bool) if i == -1 else group == i
                if kind == "omit":
                    test = ~test
                w = weight[test]
                w = w / w.sum()
                e = p[test, 1]
                yield (key, kind, i), dict(
                    n=len(w),
                    ess_weight=1.0 / (w @ w),
                    wide=w @ mass[test],
                    e_mean=w @ e,
                    high_e=w @ (e > 0.4),
                    sd_e_check=np.sqrt(w @ ((e - w @ e) ** 2)),
                )


def compute(folder, main, out):
    data = combine(
        folder,
        out,
        None,
        tags=(TAG,),
        first=FIRST,
        particles=N,
        steps=10,
        cold=40,
        name="deeper_bridge",
    )[TAG]
    large = [data["s" + str(i)] for i in range(4)]
    old = get_draws(main, TAG, HD)
    if len(old) != 4 or any(v.shape != (8192, 20) for v in old):
        raise ValueError("Check 8192-particle reference orbits")
    sets = {"large": large, "cross": [np.vstack(old), np.vstack(large)]}
    records = []
    for name, cases in sets.items():
        extra = dict(summarize(cases))
        for r in experiment(HD, TAG, None, cases):
            k = (r["variant"], r["comparison"], r["run"])
            more = extra.pop(k)
            np.testing.assert_allclose(r["start"], more["sd_e_check"], rtol=1.0e-8)
            if name == "large" and r["run"] >= 0:
                r["run"] += FIRST
            records.append(dict(series=name, **r, **more))
            if k[0] == "reference" and k[1] in ("pooled", "run", "predict"):
                print(
                    name,
                    k[1],
                    r["run"],
                    np.round(
                        [
                            more["wide"],
                            more["high_e"],
                            r["start"],
                            r["after"],
                            r["absolute"],
                            r["gain"],
                        ],
                        6,
                    ),
                    flush=True,
                )
        if extra:
            raise ValueError("Forecast coverage")
    write(records, "deeper_forecast", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT / "deeper")
    p.add_argument("--main", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    compute(**vars(p.parse_args()))
