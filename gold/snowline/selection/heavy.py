"""Secondary test of the fitted 10 to 20 Jupiter-mass interval in both OpenOrbit samples."""
import argparse
from pathlib import Path
import numpy as np

from audit import OUTPUT, P0, GROUPS, BANDS, checked, observed, require, write, band
from model import LAW
from native import MJ
from peaks import single, multiple_modes
from volume_catalogue import sample_frame, observed as counted
from volume_nss import add_nss, solutions, scaling
from volume_power import trials, period_counts, strata, score_experiment
from volume import VOLUME


def upper(d):
    x = d.loc[d.mass_mj.ge(10) & d.mass_mj.lt(20)].copy()
    if "source_id" not in x.columns:
        x = x.reset_index()
    require(x.source_id.is_unique, "Repeated secondary subsample source")
    x["fit_band"] = band(x.days, x.host_msun, x.mass_mj)
    return x


def measurements(dest, rep):
    a = sample_frame()[0]
    b = add_nss(a, solutions(VOLUME))
    nss = b[b.eligible & b.nss_candidate & b.nss_significance.ge(5.0)].copy()
    nss["days"], nss["mass_mj"] = nss.nss_period, nss.nss_mj
    obs = {"target": upper(observed()), "survey": upper(counted(a)), "nss": upper(nss)}
    rows, bins = [], []
    for j, (case, d) in enumerate(obs.items()):
        r = scaling(d, case, np.random.default_rng(202612240 + j), rep)
        r["overlap_target"] = d.source_id.isin(obs["target"].source_id).sum()
        r["overlap_survey"] = d.source_id.isin(obs["survey"].source_id).sum()
        for g in GROUPS:
            t = d[d.group == g].copy()
            nominal = P0 * np.sqrt(t.host_msun ** 3 / (t.host_msun + t.mass_mj / MJ))
            r["nominal_median_" + g] = np.median(nominal)
            r["nominal_" + g] = multiple_modes(nominal.to_numpy()[None, :])[0]
            bins.append(
                dict(
                    case=case,
                    group=g,
                    n=len(t),
                    host_median=t.host_msun.median(),
                    **{k: t.fit_band.eq(k).sum() for k in BANDS}
                )
            )
        r["nominal_ratio"] = r["nominal_high"] / r["nominal_low"]
        rows.append(r)
        print(
            case,
            len(d),
            [r["n_" + g] for g in GROUPS],
            r["ratio"],
            r["ratio_lo"],
            r["ratio_hi"],
            "nominal",
            r["nominal_ratio"],
            flush=True,
        )
    write(rows, "heavy_observed", dest)
    write(bins, "heavy_counts", dest)
    return obs, {r["case"]: r for r in rows}


def select(x):
    d = x.loc[x.selected & x.fit_mj.ge(10) & x.fit_mj.lt(20)].copy()
    d["stratum"] = strata(d, False)
    return d


def run(dest, rep, measured):
    obs, summaries = measurements(dest, rep)
    if measured:
        return
    tables = {
        k: [] for k in ("transfer", "peaks", "ratios", "critical", "power", "fits", "adequacy")
    }
    for j, case in enumerate(("target", "survey")):
        if case == "target":
            x = select(checked("target").query("injected"))
        else:
            x = select(trials())
        o = obs[case]
        n = period_counts(o, False).sum(axis=1)
        observed_ratio = summaries[case]["ratio"]
        for idx, noise in enumerate(("synthetic", "residual")):
            d = x[x.noise == noise].copy()
            tag = case + "_" + noise
            for group in GROUPS:
                z = d[d.group.eq(group)]
                weights = z.area.to_numpy()
                row = dict(
                    experiment=tag,
                    group=group,
                    stars=z.star.nunique(),
                    trials=len(z),
                    accurate=np.average(z.err.le(0.05), weights=weights),
                )
                for k, mask in (
                    ("below", z.true_mj.lt(10)),
                    ("inside", z.true_mj.ge(10) & z.true_mj.lt(20)),
                    ("above", z.true_mj.ge(20)),
                ):
                    row[k] = np.average(mask, weights=weights)
                tables["transfer"].append(row)
            for i, name in enumerate(
                (
                    "flat",
                    "period_1400_x2",
                    "radius_x2",
                    "linear_x2",
                    "linear_x5",
                    "linear_peak_only",
                    "quadratic_x5",
                )
            ):
                rows, stat = single(
                    tag,
                    d,
                    LAW[name],
                    n,
                    rep,
                    [1212210, j, idx, i],
                    observed_ratio,
                    [],
                    n,
                    summaries[case]["central"],
                )
                tables["peaks"].extend(rows)
                tables["ratios"].append(stat)
            out = score_experiment(o, x, idx, rep, label=tag, seed_offset=300 + 10 * j)
            for key, data in zip(("critical", "power", "fits", "adequacy"), out):
                tables[key].extend(data)
    for key, data in tables.items():
        write(data, "heavy_" + key, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    p.add_argument("--measured", action="store_true")
    a = p.parse_args()
    run(a.out, a.rep, a.measured)
