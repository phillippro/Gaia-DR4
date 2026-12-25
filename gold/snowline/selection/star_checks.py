"""Source-level cross-checks against Gaia DR4 and mass estimators independent of the G-only rule."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, frame, groups, write, band
from boundary import describe
from direct import ARCHIVE_MJ
from download_dr4 import refresh_ids
from dr4_epochs import DIRECT, SETS, compress, archive_manifest
from frames import INPUT, candidates, require, raw, DEFAULT_ARCHIVE
from mass_checks import possible
from overlap import invert
from native import MJ

MASS_COLS = "source_id,combination_method,m1_ref,flag,m1,m1_lower,m1_upper,m2,m2_lower,m2_upper,fluxratio,fluxratio_lower,fluxratio_upper,exoplanet_candidate_hrd_proba,lowmass_candidate_hrd_proba"


def collect_masses(base, folder):
    mass = []
    paths = []
    for tag in SETS:
        for code in ["masses", "extra"]:
            files = sorted((base / tag).glob(code + "[0-9]*.csv"))
            require(
                len(files) == {"target": 4, "field": 5, "validation": 4}[tag],
                "Incomplete NSS masses",
            )
            paths += files
            for f in files:
                z = pd.read_csv(
                    f, float_precision="round_trip", dtype={"source_id": "int64", "flag": str}
                )
                require(list(z) == MASS_COLS.split(","), "Unexpected mass table")
                mass.append(z.assign(sample=tag, supplement=code == "extra"))
    table = pd.concat(mass, ignore_index=True).sort_values(
        ["source_id", "supplement", "combination_method", "m1"]
    )
    compress(table, folder / "masses.csv.gz")
    archive_manifest(paths, base).to_csv(folder / "masses_raw.tsv", sep="\t", index=False)


def collect_flame(base, folder):
    files = sorted((base / "flame").glob("ap*.csv"))
    x = pd.concat(
        [
            pd.read_csv(
                p,
                float_precision="round_trip",
                dtype={"source_id": "int64", "flags_flame": str, "flags_flame_spec": str},
            )
            for p in files
        ],
        ignore_index=True,
    )
    x = x.sort_values("source_id")
    require(x.source_id.tolist() == refresh_ids(), "FLAME query incomplete")
    compress(x, folder / "flame.csv.gz")
    archive_manifest(files, base).to_csv(folder / "flame_raw.tsv", sep="\t", index=False)


def ap(folder):
    return pd.read_csv(
        folder / "flame.csv.gz",
        float_precision="round_trip",
        index_col="source_id",
        dtype={"flags_flame": str, "flags_flame_spec": str},
    )


def tables(folder=DIRECT):
    h = frame().query("design!='hip'").set_index("source_id")
    parts = []
    for tag in SETS:
        fit = pd.read_parquet(folder / (tag + "_real.parquet")).set_index("source_id")
        count = pd.read_csv(folder / (tag + "_counts.csv.gz"), index_col="source_id")
        require(
            fit.index.is_unique
            and set(fit.index) == set(count.index)
            and fit.n.eq(count.n.reindex(fit.index)).all(),
            "Mismatched epoch counts",
        )
        if tag == "target":
            ref = (
                candidates()
                .set_index("source_id")
                .rename(columns={"days": "admitted_days", "flag_bits": "mask_ref"})
            )
            ref["status"] = "orbital"
            ref["admitted"] = True
            ref["n"] = np.nan
        else:
            file = "field.csv.gz" if tag == "field" else "validation_hosts.csv.gz"
            ref = pd.read_csv(INPUT / file, index_col="source_id")
            ref["mask_ref"] = np.nan
        q = fit.join(
            ref[["n", "status", "admitted_days", "admitted", "mask_ref"]], rsuffix="_reference"
        )
        q = q.join(count[["raw_rows", "unique_visits", "clipped_ccd", "gate4_ccd"]])
        parts.append(q)
    a = h.join(pd.concat(parts).drop(columns=["star", "n", "k", "solution", "keep"]))
    require(a.admitted.notna().all() and a.index.is_unique and len(a) == 1760, "Missing DR4 refits")
    require(a.n_reference.isna().eq(a.design == "target").all(), "Dropped comparison")
    require(
        a.n.eq(a.n_reference).where(a.n_reference.notna(), True).all(), "Reference count changed"
    )
    a["period_rel"] = abs(a.period_days / a.admitted_days - 1)
    require(
        a.period_rel.max() < 1.0e-5
        and a.admitted.eq(a.admitted_reference).all()
        and a.status.eq(a.status_reference).all(),
        "Real orbit searches disagree",
    )
    require(
        a.bits.eq(a.mask_ref).where(a.mask_ref.notna(), True).all(), "Different warning on a target"
    )
    v = a.admitted
    a["archive_mj"] = np.nan
    corr = a.parallax_corrected_mas + a.parallax_bias_mas
    f = (a.a0_mas / corr) ** 3 / (a.period_days / 365.25) ** 2
    a.loc[v, "archive_mj"] = invert(f[v].to_numpy(), a.host_msun[v].to_numpy()) * ARCHIVE_MJ / MJ
    a["zero"] = a.bits.eq(0)
    a["selected"] = a.zero & a.archive_mj.ge(5) & a.archive_mj.lt(20)
    a["corrected"] = a.zero & a.fit_mj.ge(5) & a.fit_mj.lt(20)
    a["band"] = band(a.period_days, a.host_msun, a.archive_mj)
    t = pd.read_csv(folder / "nss.csv.gz", dtype={"flags": "Int64"}, float_precision="round_trip")
    require(t.source_id.isin(a.index).all(), "Unexpected Gaia source")
    a["astrometric_nss"] = a.index.isin(
        t[t.semi_major_axis.gt(0) & t.period.gt(0) & t.parallax.notna()].source_id
    )
    a["any_nss_orbit"] = a.index.isin(t.source_id)
    return a, t


def summary(folder, dest):
    a, t = tables(folder)
    v = candidates().set_index("source_id")
    z = t[t.source_id.isin(v.index)].join(v[["hasn", "nss_days", "nss_e"]], on="source_id")
    z["period_error_rel"] = abs(z.period / z.nss_days - 1)
    require(np.array_equal(v.hasn, v.index.isin(z.source_id)), "Missing NSS row")
    # Identify the exact archived solution among alternatives. Never select by distance to OpenOrbit.
    match = z.loc[z.groupby("source_id").period_error_rel.idxmin()]
    require(len(match) == 421 and match.period_error_rel.max() < 1.0e-8, "Unexpected NSS period")
    write(
        match[
            [
                "source_id",
                "catalogue",
                "solution_type",
                "nss_days",
                "period",
                "period_error_rel",
                "nss_e",
                "eccentricity",
                "significance",
                "gof",
            ]
        ].sort_values("source_id"),
        "nss_verified",
        dest,
    )
    write(
        match.groupby(["catalogue", "solution_type"]).size().rename("n").reset_index(),
        "nss_types",
        dest,
    )
    rows = []
    for sample, b in [
        ("candidates", a[a.design == "target"]),
        ("field_06", a[a["sample"] == "field"]),
        ("field_05", a[a["sample"] == "validation"]),
        ("fields", a[a.design == "field"]),
    ]:
        for k in ("all", *GROUPS):
            d = b if k == "all" else b[b.group == k]
            rows.append(
                dict(
                    sample=sample,
                    group=k,
                    stars=len(d),
                    raw_rows=d.raw_rows.sum(),
                    usable=d.n.sum(),
                    below_triage=int(d.status.eq("below_triage").sum()),
                    admitted=int(d.admitted.sum()),
                    absent=int((~d.admitted).sum()),
                    unflagged=int(d.zero.sum()),
                    as_archived=int(d.selected.sum()),
                    bias_corrected=int(d.corrected.sum()),
                    nss_astro=int(d.astrometric_nss.sum()),
                    nss_both=int((d.astrometric_nss & d.admitted).sum()),
                    agree=int(d.admitted.eq(d.admitted_reference).sum()),
                    n_warn_ref=int(d.mask_ref.notna().sum()),
                    max_relative_period=d.period_rel.max(),
                    median_g=d.g.median(),
                    median_n=d.n.median(),
                    median_epoch_error=d.median_sigma_mas.median(),
                )
            )
    write(rows, "dr4_census", dest)
    ids = pd.read_csv(INPUT / "hip_reference.tsv", sep="\t").source_id
    ids2 = pd.read_csv(INPUT / "overlap.tsv", sep="\t").source_id
    ids3 = pd.read_csv(INPUT / "checks/refit_check.tsv", sep="\t").source_id
    allids = set(ids) | set(ids2) | set(ids3)
    print(
        "Direct validations",
        len(a),
        "combined unique stars",
        len(allids | set(a.index)),
        "overlap",
        len(allids.intersection(a.index)),
    )
    print(pd.DataFrame(rows).query("group=='all'").to_string(index=False))
    write(
        a.reset_index()[
            [
                "source_id",
                "sample",
                "group",
                "n",
                "n_reference",
                "raw_rows",
                "unique_visits",
                "gate4_ccd",
                "clipped_ccd",
                "status",
                "admitted",
                "bits",
                "period_days",
                "admitted_days",
                "period_rel",
                "archive_mj",
                "fit_mj",
                "astrometric_nss",
                "any_nss_orbit",
                "selected",
                "corrected",
            ]
        ],
        "dr4_sources",
        dest,
    )
    epochs = pd.read_parquet(folder / "target_epochs.parquet")
    other = pd.read_parquet(INPUT / "overlap.parquet")
    x = other.merge(
        epochs, on=["source_id", "transit_id"], suffixes=("_ref", ""), validate="one_to_one"
    )
    require(len(x) == 459 and x.source_id.nunique() == 5, "Missing external epoch-level check")
    x = x.join(a[["k"]], on="source_id")
    x["sig_ref"] = x["sig"]
    x["sig"] = x.error * x.k
    stats = []
    for k in ("t", "psi", "pf", "y", "sig"):
        err = (x[k] - x[k + "_ref"]).abs()
        stats.append(dict(field=k, n=len(x), maximum=err.max(), median=err.median()))
    write(stats, "dr4_epoch_check", dest)


def nss_mass(folder):
    m = pd.read_csv(folder / "masses.csv.gz", float_precision="round_trip")
    z = m[m.combination_method.eq("ORBITAL_M1") & m.m1.gt(0)].copy()
    # A main and supplementary solution may both exist. Count once, keep
    # median host mass and the more conservative of the HRD probabilities.
    return z.groupby("source_id").agg(
        n_solutions=("m1", "size"),
        M_nss=("m1", "median"),
        m1_low=("m1_lower", "min"),
        m1_high=("m1_upper", "max"),
        prob20=("exoplanet_candidate_hrd_proba", "min"),
        prob80=("lowmass_candidate_hrd_proba", "min"),
    )


def scales(folder, dest, rep, include_ap=True):
    h = possible()
    prior = h.index[h.base]
    h = h.join(nss_mass(folder))
    estimators = ["M_nss"]
    if include_ap:
        h = h.join(ap(folder))
        estimators += ["mass_flame", "mass_flame_spec"]
    rng = np.random.default_rng(261223501)
    rows = []
    stats = []

    def add(mask, host, case):
        ix = np.asarray(mask)
        m = host[ix].to_numpy()
        x = h[ix]
        if not len(x):
            return
        mass = invert(x.fm.to_numpy(), m)
        d = pd.DataFrame(
            dict(host_msun=m, days=x.o_P.to_numpy(), mass_mj=mass, sky=x.index // (1 << 59))
        )
        counts = pd.Series(groups(m)).value_counts().reindex(GROUPS, fill_value=0)
        if counts.min() < 8:
            row = dict(case=case, n=len(x), **{"n_" + g: counts[g] for g in GROUPS})
        else:
            row = describe(d, case, rng, rep)
        row["joined"] = int((~x.base).sum())
        row["absent_from_original"] = int(len(prior.difference(x.index)))
        row["reassigned"] = int((groups(x.M1) != groups(m)).sum())
        rows.append(row)

    add(h.base, h.M1, "original")
    for estimator in estimators:
        ok = h[estimator].gt(0)
        valid = ok & h.base
        ratio = h.loc[valid, estimator] / h.loc[valid, "M1"]
        stats.append(
            dict(
                estimator=estimator,
                original=int(valid.sum()),
                no_data=int((~ok & h.base).sum()),
                n_low=int((valid & (h.M1 < 0.8)).sum()),
                n_high=int((valid & (h.M1 >= 1.0)).sum()),
                median_ratio=ratio.median(),
                median_abs_fraction=abs(ratio - 1).median(),
                p16=ratio.quantile(0.16),
                p84=ratio.quantile(0.84),
            )
        )
        host = h[estimator].where(ok, h.M1)
        fit = invert(h.fm.to_numpy(), host.to_numpy())
        gate = host.between(0.6, 1.4) & (fit >= 5) & (fit < 20)
        add(valid, h.M1, estimator + "_paired_reference")
        add(valid, host, estimator + "_paired_replaced")
        add(valid & gate, host, estimator + "_retained")
        if estimator != "M_nss":
            add(ok & gate, host, estimator + "_complete_cases")
            add(gate, host, estimator + "_mixed_reselected")
        else:
            add(h.base & gate, host, estimator + "_mixed_retained")
    for level in [0.5, 0.9]:
        add(h.base & h.prob20.ge(level), h.M1, "HRD_ge_" + str(level))
    write(stats, "independent_masses", dest)
    write(rows, "independent_scaling", dest)
    cols = ["M1", "om", "o_P", "M_nss", "n_solutions", "prob20", "prob80"]
    if include_ap:
        cols += [
            "mass_flame",
            "mass_flame_lower",
            "mass_flame_upper",
            "flags_flame",
            "evolstage_flame",
            "mass_flame_spec",
            "flags_flame_spec",
            "lum_flame",
        ]
    write(h.loc[prior, cols].reset_index(), "host_estimators", dest)
    print(pd.DataFrame(stats).to_string(index=False))
    print(pd.DataFrame(rows)[["case", "n", "alpha", "ratio", "n_high"]].to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--folder", type=Path, default=DIRECT)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--only-nss", action="store_true")
    p.add_argument("--rep", type=int, default=2048)
    x = p.parse_args()
    if x.archive:
        collect_masses(x.archive, x.folder)
        if not x.only_nss:
            collect_flame(x.archive, x.folder)
    summary(x.folder, x.out)
    scales(x.folder, x.out, x.rep, not x.only_nss)
