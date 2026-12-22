"""Descriptive audit after blind.py reveal. No training, refitting or new decisions."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
KEYS = ["source_id", "trial"]
PEAKS = ["f_a_period", "f_b_period", "o_oo_period"]
SCORES = ["r_raw", "r_clean", "r_oo"]
PROTOCOLS = ("matched", "deploy")
BINS = ("[0,0.5)", "[0.5,0.8)", "[0.8,0.95)", "[0.95,1]")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load_inputs(root=ROOT):
    """Only use the four frozen tables. The join must preserve every row."""
    cols = ["positive"]
    for p in PROTOCOLS:
        cols.extend([p+"_hy", p+"_hy_correct", p+"_oo"])
    specs = [
        ("external/native.parquet", ["positive", "P", "oo", "oo_period"]),
        ("predictions.parquet", SCORES+["hy_peak", "hy_period", "hy_deploy"]),
        ("external_features.parquet", PEAKS),
        ("results/decisions.parquet", cols),
    ]
    t = None
    for path, fields in specs:
        data = pd.read_parquet(root/path, columns=KEYS+fields)
        check(pd.api.types.is_integer_dtype(data.source_id), "Expected integer source IDs")
        check(not data[KEYS].isna().any().any() and not data.duplicated(KEYS).any(),
              f"Invalid row keys in {path}")
        if t is None:
            t = data
        else:
            n = len(t)
            t = t.merge(data, how="inner", on=KEYS, validate="one_to_one", suffixes=("", "_eval"))
            check(len(t)==n==len(data), f"Inconsistent row coverage in {path}")
    check((t.positive == t.positive_eval).all(), "Inconsistent trial labels")
    check((t.hy_deploy == t.deploy_hy).all(), "Inconsistent frozen decisions")
    check((t.matched_oo == t.oo).all() and (t.deploy_oo == t.oo).all(), "OO decision mismatch")
    a = t.oo_period.to_numpy(dtype=float, copy=True)
    a[~np.isfinite(a)] = np.nan
    check(np.array_equal(a, t.o_oo_period.to_numpy(float), equal_nan=True),
          "OO candidate changed")
    return t


def audit(t):
    """Partition positives by score and catalogue overlap. The score is descriptive only."""
    x = t.loc[t.positive.astype(bool)].copy()
    periods = x[PEAKS].to_numpy(float)
    scores = x[SCORES].to_numpy(float)
    truth = x.P.to_numpy(float)
    check(len(x)>0 and (np.isfinite(truth) & (truth>0)).all(), "Bad truth periods")
    valid = np.isfinite(periods) & (periods>0)
    check(valid.any(axis=1).all(), "Every row must have a candidate")
    check(np.isfinite(scores).all() and (scores[~valid]==-1.).all()
          and (scores[valid]>=0).all() and (scores[valid]<=1).all(), "Bad candidate scores")
    best = scores.argmax(axis=1)
    idx = np.arange(len(x))
    check((x.hy_peak.to_numpy()==best).all(), "Peak index mismatch")
    check(np.array_equal(periods[idx,best],x.hy_period.to_numpy(float)), "Chosen period mismatch")
    maximum = scores[idx,best]
    scores_bin = np.searchsorted([.50,.80,.95],maximum,side="right")
    good = valid & (np.abs(periods/truth[:,None] - 1.) < .05)
    right = good[idx,best]
    any_right = good.any(axis=1)
    misrank = any_right & ~right
    all_wrong = ~any_right
    oo = x.oo.to_numpy(bool)
    total = len(x)
    output = []
    for p in PROTOCOLS:
        selected = x[p+"_hy"].to_numpy(bool)
        check(np.array_equal(selected & right, x[p+"_hy_correct"].to_numpy(bool)),
              f"Inconsistent 5% recovery in {p}")
        pools = {"all_positive":np.ones(total,dtype=bool), "hy_selected":selected,
                 "both_selected":selected & oo, "hy_only":selected & ~oo,
                 "hy_not_selected":~selected}
        for subset, pool in pools.items():
            for b, label in enumerate(("all",)+BINS):
                mask = pool if b==0 else pool & (scores_bin==b-1)
                n = int(mask.sum())
                def count(v):
                    return int((mask & v).sum())
                def rate(v):
                    return count(v)/n if n else np.nan
                check(count(right)+count(misrank)+count(all_wrong)==n, "Invalid partition")
                check(count(selected & right)+count(selected & misrank)
                      +count(selected & all_wrong)+count(~selected)==n, "Invalid blind accounting")
                output.append(dict(protocol=p, subset=subset, score_bin=label,
                    n_positive=total, n=n, hosts=int(x.loc[mask,"source_id"].nunique()),
                    mean_score=maximum[mask].mean() if n else np.nan,
                    n_correct=count(right), n_any=count(any_right),
                    n_misrank=count(misrank), n_all_wrong=count(all_wrong),
                    correct_rate=rate(right), any_rate=rate(any_right),
                    n_selected=count(selected), n_recovered=count(selected & right),
                    n_selected_misrank=count(selected & misrank),
                    n_selected_all_wrong=count(selected & all_wrong),
                    n_missed=count(~selected), n_missed_with_correct_peak=count(~selected & right),
                    n_missed_with_any=count(~selected & any_right),
                    recovery_contribution=count(selected & right)/total,
                    n_available_oo=count(valid[:,2]),
                    n_chosen_raw=count(best==0), n_chosen_clean=count(best==1),
                    n_chosen_oo=count(best==2)))
    return pd.DataFrame(output)


def main():
    t = load_inputs()
    result = audit(t)
    result.to_csv(ROOT/"results/peak_audit.csv", index=False)
    print(result.loc[result.score_bin.eq("all"),
          ["protocol","subset","n","n_correct","n_any","n_misrank","n_all_wrong",
           "correct_rate","any_rate","n_recovered","n_missed"]].to_string(index=False))


if __name__ == "__main__":
    main()
