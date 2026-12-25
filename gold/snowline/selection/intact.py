"""Does leaving the Gaia measurements intact change outer recovery and the peak comparison?"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import OUTPUT, GROUPS, band, calibration, write, require
from intact_native import cohort
from model import LAW
from peaks import multiple_modes, single
from volume import VOLUME
from volume_catalogue import observed, sample_frame
from volume_power import period_counts, score_experiment, strata, trials

KEYS = ["star", "block", "trial"]
LAWS = (
    "flat",
    "period_1400_x2",
    "radius_x2",
    "linear_x2",
    "linear_x5",
    "linear_peak_only",
    "quadratic_x5",
)
NOISE = ("intact", "synthetic", "residual")


def accepted(z):
    return z.bits.eq(0) & z.fit_mj.ge(5.0) & z.fit_mj.lt(20.0)


def records(folder=VOLUME):
    d = cohort(folder)
    x = pd.read_parquet(folder / "intact.parquet")
    h = d["star source_id donor_id host_msun group stratum weight half near".split()]
    x = (
        x.merge(h, on="star", how="left", validate="many_to_one")
        .sort_values(KEYS)
        .reset_index(drop=True)
    )
    require(
        x.source_id.notna().all() and x.star.nunique() == 1323 and not x.duplicated(KEYS).any(),
        "Unexpected intact exposure",
    )
    require(x.groupby("star").size().eq(48).all(), "Incomplete intact injection pairs")
    require(
        x.bits.ge(0).equals(x.admitted) and x.solution.notna().equals(x.admitted), "Invalid masks"
    )
    calibration(x)
    x["selected"] = accepted(x)
    x["fit_band"] = band(x.period_days, x.host_msun, x.fit_mj)
    x["true_band"] = band(x.true_days, x.host_msun, x.true_mj)
    x["err"] = abs(x.period_days / x.true_days - 1.0)
    x["noise"] = "intact"
    x["area"] *= x.weight
    q = trials(folder)
    cols = (
        KEYS
        + (
            " source_id donor_id area host_msun group stratum weight half near true_days true_mj "
            "true_e noise admitted bits fit_mj period_days sigma_period_days err fit_band true_band selected"
        ).split()
    )
    items = [x[cols]]
    for name in NOISE[1:]:
        a = q[q.noise.eq(name) & q.star.isin(d.star)].sort_values(KEYS).reset_index(drop=True)
        require(a.selected.equals(accepted(a)), "Selection mismatch")
        for k in KEYS + ["source_id", "true_days", "true_mj", "true_e", "area", "true_band"]:
            np.testing.assert_array_equal(a[k], x[k])
        items.append(a[cols])
    return pd.concat(items, ignore_index=True)


def metrics(x):
    delta = abs(x.period_days - x.true_days)
    broad = x.err.le(0.05) | delta.le(3.0 * x.sigma_period_days)
    return dict(
        admission=x.admitted,
        catalogue_agreement=x.admitted & broad,
        strict_agreement=x.admitted & x.err.le(0.05),
        zero=x.bits.eq(0),
        selected=x.selected,
        accurate=x.selected & x.err.le(0.05),
        same=x.selected & x.fit_band.eq(x.true_band),
    )


def compare(x, rep):
    """Bootstrap the paired response at star level within each sky and distance cell."""
    d = x[x.true_mj.ge(5.0) & x.true_mj.lt(20.0)].copy()
    for k, v in metrics(d).items():
        d[k] = v.astype(bool)
    rows, checks = [], []
    for j, g in enumerate(GROUPS):
        c = d[d.group.eq(g)]
        stars = c[["star", "stratum"]].drop_duplicates().sort_values("star").set_index("star")
        rng = np.random.default_rng([26122391, j])
        for key in ("all", "inner", "centre", "outer"):
            a = c if key == "all" else c[c.true_band.eq(key)]
            multi = {}
            for noise in NOISE:
                w = a[a.noise.eq(noise)]
                v = w.area.to_numpy()
                row = dict(group=g, band=key, noise=noise, n=len(w), stars=w.star.nunique())
                for label in metrics(w):
                    row[label] = int(w[label].sum())
                    row["p_" + label] = np.average(w[label], weights=v)
                rows.append(row)
                for label in ("selected", "accurate"):
                    multi[noise + "_" + label] = (
                        (w.area * w[label])
                        .groupby(w.star)
                        .sum()
                        .reindex(stars.index, fill_value=0.0)
                    )
                multi["area"] = w.area.groupby(w.star).sum().reindex(stars.index, fill_value=0.0)
            tab = pd.DataFrame(multi, index=stars.index)
            res = np.zeros((rep + 1, len(tab.columns)))
            for cell, t in tab.groupby(stars.stratum):
                m = len(t)
                res[0] += t.sum().values
                res[1:] += rng.multinomial(m, np.full(m, 1.0 / m), size=rep) @ t.values
            z = pd.DataFrame(res, columns=tab.columns)
            require((z.area > 0).all(), "Empty bootstrap exposure")
            for name in ("synthetic", "residual"):
                for k in ("selected", "accurate"):
                    v = (z["intact_" + k] - z[name + "_" + k]) / z.area
                    checks.append(
                        dict(
                            group=g,
                            band=key,
                            reference=name,
                            metric=k,
                            difference=v.iloc[0],
                            lo=v.iloc[1:].quantile(0.025),
                            hi=v.iloc[1:].quantile(0.975),
                            replicates=rep,
                        )
                    )
    return rows, checks


def run(folder, dest, rep):
    d = records(folder)
    rows, checks = compare(d, rep)
    write(rows, "intact_efficiency", dest)
    write(checks, "intact_contrasts", dest)
    obs = observed(sample_frame(folder)[0])
    counts = period_counts(obs, False).sum(axis=1)
    modes = [multiple_modes(obs.days[obs.group == g].to_numpy()[None, :])[0] for g in GROUPS]
    ratio = modes[2] / modes[0]
    peaks, stats = [], []
    tables = [[], [], [], []]
    for j, noise in enumerate(NOISE):
        z = d[d.selected & d.noise.eq(noise)].copy()
        z["stratum"] = strata(z, False)
        for i, k in enumerate(LAWS):
            a, b = single(
                noise,
                z,
                LAW[k],
                counts,
                rep,
                [202612249, j, i],
                ratio,
                [],
                counts,
                int(obs.fit_band.eq("centre").sum()),
            )
            peaks.extend(a)
            stats.append(b)
        results = score_experiment(
            obs, d, 0, rep, label=noise, noise_override=noise, seed_offset=401 + j
        )
        for tab, r in zip(tables, results):
            tab.extend(r)
    write(peaks, "intact_peaks", dest)
    write(stats, "intact_ratios", dest)
    for name, tab in zip(("critical", "power", "fits", "adequacy"), tables):
        write(tab, "intact_" + name, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    a = p.parse_args()
    run(a.folder, a.out, a.rep)
