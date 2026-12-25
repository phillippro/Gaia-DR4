"""Transfer of injected eccentricities through the GJCC pilot detection decisions."""
import gzip
import io
from hashlib import sha256

import numpy as np
import pandas as pd

from catalogue import HERE, classify, require, window
from estimates import bootstrap_means, interval
from analyze import NOISE, M_EDGES, P_EDGES, matched_rates

PILOT = "173141faf600e2f2b1c04b218027d391e58453d6c8b3d182dc58f93f96f04fe9"
DEFAULT_PILOT = HERE / "inputs/pilot.csv.gz"
RANGES = [("1-4", 1, 4), ("4-10", 4, 10), ("10-23", 10, 23), ("2-8", 2, 8)]


def load_pilot(path):
    data = gzip.decompress(path.read_bytes())
    types = {"source_id": "int64", "region": str}
    t = pd.read_csv(io.BytesIO(data), dtype=types)
    if sha256(data).hexdigest() != PILOT:
        # A local replay can differ in the last place across math libraries.
        ref = gzip.decompress(DEFAULT_PILOT.read_bytes())
        require(sha256(ref).hexdigest() == PILOT, "Invalid packaged geometry file")
        expected = pd.read_csv(io.BytesIO(ref), dtype=types)
        require(list(expected.columns) == list(t.columns), "Unknown schema")
        for k in expected:
            if expected[k].dtype.kind == "f":
                np.testing.assert_allclose(expected[k], t[k], rtol=1e-13, atol=1e-13)
            else:
                pd.testing.assert_series_equal(expected[k], t[k], check_exact=True)
    require(len(t) == 25698 and t.source_id.nunique() == 735 and t.region.nunique() == 12
            and not t.duplicated(["source_id", "j"]).any(), "Invalid geometry keys")
    require((t.mass_mj.ge(1) & t.mass_mj.lt(23)).all(), "Wrong pilot mass range")
    t["window"] = window(t.e)
    for noise in NOISE:
        detected, hit = t[noise+"_det"].eq(1), t[noise+"_hit"]
        t[noise+"_p5"] = detected & hit.ge(1)
        t[noise+"_p1"] = detected & hit.eq(2)
    return classify(t)


def summarize_pilot(t):
    rng = np.random.default_rng(619122026)
    totals, contrasts = [], []
    p = t[t.days.between(300, 3000)]
    for domain, part in [("period", p), ("common", p[(p.distance_pc <= 200) & (p.host_msun <= 1)])]:
        for label, a, b in RANGES:
            x = part[part.mass_mj.ge(a) & part.mass_mj.lt(b)]
            for win, y in x.groupby("window"):
                for noise in NOISE:
                    det, p5, p1, ctrl = [y[noise + "_" + k].sum() for k in ["det", "p5", "p1", "control"]]
                    totals.append((domain, label, noise, win, len(y), y.source_id.nunique(),
                                   y.region.nunique(), det, p5, p1, ctrl, det/len(y), p5/len(y)))
            # Matched hosts only. Each true eccentricity window gets its own within-host rate.
            pairs = matched_rates(x, "window", ["low", "high"])
            regions = pairs.index.get_level_values("region")
            for noise in NOISE:
                for metric in ["det", "p5", "p1"]:
                    y = pairs[noise + "_" + metric]
                    diff = y.low - y.high
                    omit = [diff[regions != k].mean() for k in regions.unique()]
                    lo, hi = interval(bootstrap_means(diff, rng))
                    contrasts.append((domain, label, noise, metric, len(y), regions.nunique(),
                                      y.low.mean(), y.high.mean(), diff.mean(), lo, hi, min(omit), max(omit)))
    return {
        "injections": pd.DataFrame(totals, columns=(
            "domain mass noise window draws hosts regions det p5 p1 control_alarms detection recovery5").split()),
        "matched_stars": pd.DataFrame(contrasts, columns=(
            "domain mass noise metric hosts regions low high low_minus_high lo hi omit_min omit_max").split())
    }


def project(t):
    """Specify one smooth e distribution at every mass and propagate through trial outcomes."""
    def width(v, edges):
        return np.diff(np.log(edges))[np.searchsorted(edges, v, side="right")-1]

    p = t[t.days.between(300, 3000)]
    # Proposal is log-uniform within each original cell, uniform in e over [0,.9).
    base = width(p.days, P_EDGES)*width(p.mass_mj, M_EDGES)/p.n_geom
    rows = []
    for case, weights in [("uniform", base), ("beta_2_3", base*p.e*(1-p.e)**2)]:
        for label, a, b in RANGES:
            x = p[p.mass_mj.ge(a) & p.mass_mj.lt(b)]
            for stage in ["input", "empirical_det", "empirical_p5", "synthetic_det", "synthetic_p5"]:
                y = x if stage == "input" else x[x[stage].eq(1)]
                w = weights.loc[y.index]
                per_host = w.groupby(y.source_id).sum()
                reg = pd.DataFrame(dict(total=w, sum_e=w*y.e)).groupby(y.region).sum()
                total = reg.sum()
                rest = total - reg.reindex(x.region.unique(), fill_value=0)
                require(rest.total.gt(0).all(), "A single region supplies all detections")
                om = rest.sum_e / rest.total
                rows.append([case, label, stage, len(y), len(per_host),
                             per_host.sum()**2/(per_host**2).sum(), total.sum_e/total.total,
                             om.min(), om.max()])
    return pd.DataFrame(rows, columns=(
        "population mass stage draws hosts effective_hosts true_mean_e omit_min omit_max").split())
