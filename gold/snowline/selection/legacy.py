"""A radial-velocity control. Projected masses and released recoveries only."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, groups, require, write
from legacy_inputs import BASE
from cui import BASE as CUI

SAMPLES = ("dwarf", "in_range")
MASSES = ((5.0, 20.0), (5.0, 10.0), (10.0, 20.0))
NREP = 4096


def read():
    h = pd.read_table(BASE / "stars.tsv", dtype={"name": "str"})
    p = pd.read_table(BASE / "signals.tsv", dtype={"hostname": "str"})
    x = pd.read_parquet(BASE / "injections.parquet")
    require(
        len(h) == 719
        and h.name.is_unique
        and h.archive_n.eq(1000).all()
        and h.unique_indices.eq(1000).all(),
        "Missing or repeated trial star",
    )
    require(
        len(x) == h.retained.sum() and not x.duplicated(["name", "trial"]).any(),
        "Trial count error",
    )
    np.testing.assert_array_equal(
        x.groupby("name").size().reindex(h.name, fill_value=0), h.retained
    )
    require(set(p.hostname) <= set(h.name) and len(p) == 330, "Unmatched observed host")
    pops = p.status.value_counts()
    require(pops["K"] == 164 and pops["C"] == 14, "Changed CLS candidates")
    p = p[p.status.isin(["K", "C"])].copy().rename(columns={"hostname": "name"})
    require(
        np.isfinite(p[["mass_med", "axis_med", "per_med"]].to_numpy()).all(), "Missing best orbit"
    )
    h["group"] = groups(h.mass_c)
    h.loc[~h.in_range, "group"] = "outside"
    fields = ["name", "mass_c", "dwarf", "in_range", "group", "visits", "span_yr"]
    p = p.merge(h[fields], on="name", validate="many_to_one")
    x = x.merge(h[fields], on="name", validate="many_to_one")
    require(
        x.inj_mj.ge(5.0).all()
        and x.inj_mj.lt(20.0).all()
        and x.loc[x.recovered, ["rec_period", "fit_mj"]].notna().all().all(),
        "Incorrect mass range or absent fit",
    )
    x["accurate"] = x.recovered & abs(x.rec_period / x.inj_period - 1.0).le(0.05)
    return h, p, x


def intervals(a, p, m):
    offset = np.log10(a / (2.7 * m))
    return {
        "all": np.ones(len(p), dtype=bool),
        "au2_5": (a >= 2.0) & (a < 5.0),
        "au5_20": (a >= 5.0) & (a < 20.0),
        "inner": (offset >= -0.225) & (offset < -0.075),
        "central": (offset >= -0.075) & (offset < 0.075),
        "outer": (offset >= 0.075) & (offset < 0.225),
        "same_days": (p >= 1814.0) & (p < 3045.0),
    }


def within(d, lo, hi):
    return (d >= lo) & (d < hi)


def summarize(h, p, x, rep=NREP):
    counts, rate = [], []
    for case in SAMPLES:
        for j, group in enumerate((*GROUPS, "all")):
            host = h[h[case] & (h.group.eq(group) if group != "all" else True)]
            rng = np.random.default_rng([261224742, j, SAMPLES.index(case)])
            # Resample all targets in this group, including ones without a trial in a particular bin.
            weights = rng.multinomial(
                len(host), np.full(len(host), 1.0 / len(host)), size=rep
            ).astype(float)
            z = x[x.name.isin(host.name)]
            d = p[p.name.isin(host.name)]
            hk = pd.Index(host.name)
            take = hk.get_indexer(z.name)
            obs_regions = intervals(d.axis_med, d.per_med, d.mass_c)
            sim_regions = intervals(z.inj_au, z.inj_period, z.mass_c)
            for lo, hi in MASSES:
                proj = within(d.mass_med, lo, hi)
                trial = within(z.inj_mj, lo, hi)
                right = z.accurate & within(z.fit_mj, lo, hi)
                for key, r in obs_regions.items():
                    sub = d[proj & r]
                    base = dict(
                        sample=case,
                        group=group,
                        stars=len(host),
                        mass_low=int(lo),
                        mass_high=int(hi),
                        region=key,
                        median_years=host.span_yr.median(),
                    )
                    robust = np.nan
                    if key in ("au2_5", "au5_20"):
                        r0, r1 = (2.0, 5.0) if key == "au2_5" else (5.0, 20.0)
                        robust = int(
                            (
                                sub.mass_minus.ge(lo)
                                & sub.mass_plus.lt(hi)
                                & sub.axis_minus.ge(r0)
                                & sub.axis_plus.lt(r1)
                            ).sum()
                        )
                    counts.append(
                        dict(
                            **base,
                            companions=len(sub),
                            hosts=sub.name.nunique(),
                            without_candidate=len(host) - sub.name.nunique(),
                            inside=robust,
                            known=sub.status.eq("K").sum(),
                            revision=sub.status.eq("C").sum()
                        )
                    )
                    keep = (trial & sim_regions[key]).to_numpy()
                    idx = take[keep]
                    denom = np.bincount(idx, minlength=len(hk))
                    rec = z.recovered.to_numpy()[keep]
                    ok = z.accurate.to_numpy()[keep]
                    hits = np.bincount(idx, right.to_numpy()[keep], minlength=len(hk))
                    require(
                        denom.sum() > 0 and np.all(hits <= denom), "No trials or invalid outcome"
                    )
                    # Multiplicities act on all trials performed for each star.
                    boot = weights @ np.stack([hits, denom], axis=1)
                    require(np.min(boot[:, 1]) > 0, "No coverage after resampling")
                    lower, upper = np.quantile(boot[:, 0] / boot[:, 1], [0.025, 0.975])
                    rate.append(
                        dict(
                            **base,
                            exposed=int((denom > 0).sum()),
                            trials=len(idx),
                            recovered=rec.sum(),
                            accurate=ok.sum(),
                            selected=int(hits.sum()),
                            p_recovered=rec.mean(),
                            p_accurate=ok.mean(),
                            p_selected=hits.sum() / len(idx),
                            lower=lower,
                            upper=upper,
                            replicates=rep
                        )
                    )
    return counts, rate


def cross(h, p):
    c = pd.read_table(CUI / "companions.tsv")
    lookup = pd.read_table(CUI / "hipparcos.tsv")[["hip_id", "host"]]
    hd = pd.read_csv(CUI / "cross7.csv", dtype={"hd": "Int64", "hip": "int64"})
    x = c.merge(lookup, on="host", validate="many_to_one").merge(
        hd, left_on="hip_id", right_on="hip", validate="many_to_one"
    )
    result = []
    for r in x.itertuples():
        names = set(["hip" + str(r.hip), r.host.lower().replace("hd", "")])
        if pd.notna(r.hd):
            names.add(str(r.hd))
        chosen = h[h.name.isin(names)]
        require(len(chosen) <= 1, "Ambiguous target aliases")
        if not len(chosen):
            continue
        name = chosen.name.item()
        obs = p[p.name == name]
        row = dict(
            host=r.host,
            hip=r.hip,
            orbit=r.orbit,
            name=name,
            dwarf=chosen.dwarf.item(),
            mass_cui=r.mass,
            au_cui=r.au,
            days_cui=r.years * 365.25,
            n_KC=len(obs),
            agree5=False,
            agree20=False,
            matched_projected=False,
        )
        if len(obs):
            errors = abs(obs.per_med / row["days_cui"] - 1.0)
            f = obs.loc[errors.idxmin()]
            row.update(
                pl_index=f.pl_index,
                status=f.status,
                days_rv=f.per_med,
                msini=f.mass_med,
                au_rv=f.axis_med,
                frac=errors.min(),
                agree5=errors.min() <= 0.05,
                agree20=errors.min() <= 0.20,
                matched_projected=(errors.min() <= 0.20 and 5 <= f.mass_med < 20),
            )
        result.append(row)
    d = pd.DataFrame(result)
    require(not d[d.agree20].duplicated(["name", "pl_index"]).any(), "Repeated survey orbit")
    return d


def run(out):
    h, p, x = read()
    coverage, performance = summarize(h, p, x)
    a = cross(h, p)
    v = p[p.in_range & within(p.mass_med, 5.0, 20.0)].copy()
    v["region"] = np.select(
        [v.axis_med < 2, v.axis_med < 5, v.axis_med < 20],
        ["below", "au2_5", "au5_20"],
        default="beyond",
    )
    v["cui_match20"] = [
        ((a.name == r.name) & (a.pl_index == r.pl_index) & a.agree20).any() for r in v.itertuples()
    ]
    write(coverage, "legacy_counts", out)
    write(performance, "legacy_recovery", out)
    write(a, "legacy_overlap", out)
    write(v, "legacy_orbits", out)
    print(len(h), h.dwarf.sum(), len(x), len(v), len(a), a.agree20.sum(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    run(parser.parse_args().out)
