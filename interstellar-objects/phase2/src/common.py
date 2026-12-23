from pathlib import Path
import numpy as np
import pandas as pd
import sys, os
from astropy.time import Time

P = Path(__file__).resolve().parents[1]
B = P.parent / "baseline"
sys.path.insert(0, str(B / "src"))
O = P / "observations"
R = P / "results"
C = Path(os.environ.get("P2_CACHE", P / "runs" / "cache")).resolve()
for folder in [O, R, C, P / "figures"]:
    folder.mkdir(exist_ok=True, parents=True)
ids = pd.read_csv(P / "inputs" / "priority.csv").source_id.tolist()
bundle = pd.read_csv(B / "data" / "linked.csv").sort_values("epoch")
sel = bundle[bundle.source_id.isin(ids)].copy()
sel["visit"] = sel.groupby("source_id").cumcount() + 1
sel["tid"] = sel.transit_id
jd0 = 2455197.5
sel["utc"] = Time(sel.epoch.to_numpy() + jd0, format="jd", scale="tcb").utc.isot
sel["tutc"] = Time(sel.epoch.to_numpy() + jd0, format="jd", scale="tcb").utc.jd - jd0
from scan import vec


def near(a, b, r, d):
    return np.linalg.norm(vec(a, b) - vec(r, d), axis=-1) * 206264.806247
