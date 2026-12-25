"""Matched robustness calculations for H and L. Run after kozai.py."""
import argparse
import json
import numpy as np
from kozai import (ROOT, CACHE, sample, fingerprint, evolve, PER_CHAIN, CHAINS,
                   take, fourth_parameters, integrate4, fraction, TOL, STEP, BOUNDARY)

SEED = 4113
N_PER_CHAIN = 50


def summarize(v, group):
    code = v.get("code")
    full = v["duration"] >= v["years"]-1.e-5
    events = dict(low=v["emin"] < .1, low_complete=(v["emin"] < .1) & full,
                  stopped=~full, low_half=v["emin"] < .5)
    if code is not None:
        events.update(libration=np.isin(code,[2,3]), circulation=code==4,
                      other=np.isin(code,[1,5]))
    return {k:fraction(val,group) for k,val in events.items()}


def run(k, workers):
    d = sample(k)
    rng = np.random.default_rng(SEED)
    idx = np.concatenate([i*PER_CHAIN+rng.choice(PER_CHAIN,N_PER_CHAIN,replace=False)
                          for i in range(CHAINS)])
    group = idx//PER_CHAIN
    p = fourth_parameters(take(d,idx))
    with np.load(CACHE/f"{k}.npz",allow_pickle=False) as a:
        assert json.loads(str(a["meta"]))["draws"]==fingerprint(d)
        base = {key:a[key][idx] for key in ("code","duration","emin","emax")}
    base["years"] = 1_000_000
    result = {"reference":summarize(base,group)}
    for name,options in [("fine",dict(tol=TOL/10.,step=STEP//2)),
                         ("q02",dict(qstop=.02)),("q05",dict(qstop=.05))]:
        v = evolve(p, workers, **options)
        v["years"] = base["years"]
        item = summarize(v,group)
        item["changed_label"] = int(np.sum(base["code"] != v["code"]))
        item["changed_libration"] = int(np.sum(np.isin(base["code"],[2,3])!=np.isin(v["code"],[2,3])))
        if name=="fine":
            item["max_abs_min_e"] = float(np.max(abs(base["emin"]-v["emin"])))
        result[name] = item
        print(k,name, "lib",item["libration"]["n"],"changed",item["changed_libration"],
              "low",item["low"]["n"],"stopped",item["stopped"]["n"],flush=True)
    v = integrate4(p, years=-1.e7, workers=workers, tol=TOL, qstop=BOUNDARY)
    v["years"] = 10_000_000
    assert np.all(v["emin"] <= base["emin"]+1.e-7)
    assert np.all(v["duration"] >= base["duration"]-1.e-6)
    result["long"] = summarize(v,group)
    print(k,"low e in 1 and 10 Myr",result["reference"]["low"]["n"],result["long"]["low"]["n"],flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,choices=range(1,5),default=4)
    args = p.parse_args()
    result = dict(seed=SEED, per_chain=N_PER_CHAIN, n=N_PER_CHAIN*CHAINS,
                  inputs={k:fingerprint(sample(k)) for k in "HL"},
                  fits={k:run(k,args.workers) for k in "HL"})
    (ROOT/"results/kozai_sensitivity.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
