"""Stellar-twin and catalogue membership diagnostics on the counted Gaia frame."""
import argparse
from pathlib import Path
import io

import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, band, write, require
from dr4_epochs import DIRECT, archive_manifest
from frames import DEFAULT_ARCHIVE, raw
from star_checks import MASS_COLS
from volume import VOLUME, parent
from volume_catalogue import sample_frame
from volume_nss import add_nss, solutions, scaling

HRD = "exoplanet_candidate_hrd_proba"
EXO = "source_id,origin,solution_type,gaia_candidate_id,gaia_confirmed_id,known_system"


def sql(code, count=False):
    """Partition the main mass list for the time limits of anonymous archive jobs."""
    if code == "exo":
        return (
            "SELECT "
            + ("COUNT(*) AS n" if count else EXO)
            + " FROM gaiadr4.gaia_exoplanet_candidates"
        )
    t = "nss_masses" + ("_supp" if code == "1" else "")
    fields = "COUNT(*) AS n" if count else ",".join("n." + k for k in MASS_COLS.split(","))
    cut = ""
    if code != "1":
        _, j, intervals = map(int, code.split("_"))
        lo, hi = ((k * 12 << 59) // intervals for k in (j, j + 1))
        cut = f" AND n.source_id >= {lo} AND n.source_id < {hi}"
    return (
        f"SELECT {fields} FROM gaiadr4.{t} AS n JOIN gaiadr4.gaia_source AS g "
        "ON g.source_id=n.source_id WHERE g.parallax >= 5 AND g.parallax_error > 0 "
        "AND g.parallax >= 10*g.parallax_error AND g.phot_g_mean_mag >= 6 "
        "AND g.phot_g_mean_mag < 15 AND g.bp_rp >= 0.3 AND g.bp_rp < 2.1 "
        "AND n.combination_method='ORBITAL_M1'" + cut
    )


def acquire(folder, root, fetch):
    from download_dr4 import AIP, reply, completed

    ids = parent(folder).source_id
    dr = root / "hrd"
    dr.mkdir(exist_ok=True, parents=True)
    frames, paths, checks = [], [], []
    for code in ("0_0_4", "0_1_4", "0_2_4", "0_3_4", "1", "exo"):
        for count in (True, False):
            path = dr / (("sn" if count else "sr") + code + ".csv")
            if fetch and not path.exists():
                q = dict(
                    REQUEST="doQuery",
                    LANG="ADQL",
                    MAXREC=100000,
                    FORMAT="csv",
                    QUERY=sql(code, count),
                )
                job = completed(AIP + "tap/async", q)
                data = reply(job + "/results/result")
            else:
                data = path.read_bytes()
            x = pd.read_csv(
                io.BytesIO(data),
                float_precision="round_trip",
                dtype={"source_id": "int64", "flag": str},
            )
            if count:
                require(list(x) == ["n"] and len(x) == 1, "No independent count")
                n = int(x.n.iloc[0])
            else:
                columns = EXO if code == "exo" else MASS_COLS
                require(list(x) == columns.split(",") and n == len(x), "Short HRD response")
                if code != "exo":
                    require(
                        x.source_id.isin(ids).all() and x.combination_method.eq("ORBITAL_M1").all(),
                        "Different membership or stellar inference method",
                    )
                    frames.append(x.assign(supplement=code == "1"))
                else:
                    published = x
                checks.append(
                    dict(partition=code, expected=n, received=len(x), hosts=x.source_id.nunique())
                )
            if not path.exists():
                path.write_bytes(data)
            paths.append(path)
    for name, tab in [("hrd", pd.concat(frames, ignore_index=True)), ("published", published)]:
        tab.sort_values("source_id").to_parquet(
            folder / (name + ".parquet"), index=False, compression="zstd", compression_level=9
        )
    pd.DataFrame(checks).to_csv(folder / "hrd_counts.tsv", sep="\t", index=False)
    archive_manifest(paths, root).to_csv(folder / "hrd_raw.tsv", sep="\t", index=False)


def collapse(t):
    """A source can have several NSS mass estimates. Take the minimum HRD probability."""
    return t.groupby("source_id").agg(
        prob20=(HRD, "min"),
        M_orbital=("m1", "median"),
        n_values=(HRD, "count"),
        n_rows=(HRD, "size"),
    )


def read(folder, dest):
    d = pd.read_parquet(folder / "hrd.parquet")
    e = pd.read_parquet(folder / "published.parquet")
    ck = pd.read_csv(folder / "hrd_counts.tsv", sep="\t")
    require(
        len(ck) == 6 and ck.received.eq(ck.expected).all() and ck.received.sum() == len(d) + len(e),
        "Missing survey comparison file",
    )
    h = parent(folder)
    require(d.source_id.isin(h.source_id).all(), "HRD sample not in parent query")
    require(d[HRD].dropna().between(0.0, 1.0).all(), "Invalid HRD probability")
    r = collapse(d)
    x = pd.read_csv(DIRECT / "masses.csv.gz", float_precision="round_trip", dtype={"flag": str})
    s = collapse(x[x.combination_method.eq("ORBITAL_M1") & x.source_id.isin(h.source_id)])
    v = r.reindex(s.index)
    for k in ("prob20", "M_orbital", "n_values", "n_rows"):
        np.testing.assert_allclose(v[k], s[k], rtol=2.0e-6, equal_nan=True)
    write(
        [
            dict(
                rows=len(d),
                unique_stars=len(r),
                supplied=r.prob20.count(),
                repeated=r.n_rows.gt(1).sum(),
                ESA_stars=len(s),
                max_abs_difference=(v.prob20 - s.prob20).abs().max(),
                with_orbit_mass=r.M_orbital.count(),
            )
        ],
        "volume_hrd_check",
        dest,
    )
    print("NSS HRD rows", len(d), "hosts", len(r), "checked against ESA", len(s), flush=True)
    print(
        "Published planet list",
        len(e),
        "rows",
        e.source_id.nunique(),
        "distinct sources",
        flush=True,
    )
    return r, e


def annotations(a, r, e, dest):
    # Some published planet candidates refer to different planets orbiting one star.
    # Attach membership once, without transferring the identity of a particular orbit.
    d, g = raw(DEFAULT_ARCHIVE)
    b = a[a.eligible].copy().join(r)
    b["nss_ref"] = b.nss_candidate & b.nss_significance.ge(5.0)
    b["published"] = b.index.isin(e.source_id)
    b["exo_tag"] = b.index.isin(
        e.loc[e.origin.fillna("").str.split(";").map(lambda tags: "ExoProba" in tags), "source_id"]
    )
    b["working"] = b.index.isin(g.index)
    b["compiled"] = b.index.isin(d.index)
    b["compiled_clean"] = d.clean.reindex(b.index, fill_value=False)
    b["compiled_pass"] = d.clean.reindex(b.index, fill_value=False) & d.o_ok.reindex(
        b.index, fill_value=False
    )
    rows = []
    for key, ids in [
        ("all_sky", e.source_id),
        ("GOLD", g.index),
        ("eligible", b.index),
        ("OO", b.index[b.selected]),
        ("NSS", b.index[b.nss_ref]),
        ("both", b.index[b.selected & b.nss_ref]),
    ]:
        y = pd.Index(ids).unique()
        h = e[e.source_id.isin(y)]
        tagged = h.origin.fillna("").str.split(";").map(lambda x: "ExoProba" in x)
        rows.append(
            dict(
                sample=key,
                stars=len(y),
                published_rows=len(h),
                published_hosts=h.source_id.nunique(),
                exo_tag=h.loc[tagged, "source_id"].nunique(),
                GOLD=y.isin(g.index).sum(),
                compiled=y.isin(d.index).sum(),
                HRD=y.isin(r.index[r.prob20.notna()]).sum(),
            )
        )
    write(rows, "volume_membership", dest)
    print(pd.DataFrame(rows).to_string(index=False), flush=True)
    return b


def screens(b):
    # Require an explicit published probability for thresholded rows.
    yes = b.eligible
    yield "baseline", yes
    yield "HRD_available", b.prob20.notna()
    yield "HRD_050", b.prob20.ge(0.5)
    yield "HRD_090", b.prob20.ge(0.9)
    yield "HRD_100", b.prob20.eq(1.0)
    yield "HRD_090_or_missing", b.prob20.ge(0.9) | b.prob20.isna()
    yield "published", b.published
    yield "published_exo_tag", b.exo_tag
    yield "working_list", b.working
    yield "outside_working_list", ~b.working
    yield "compiled_clean", b.compiled_clean
    yield "stellar_06_12", b.host_msun.le(1.2)


def report(folder, dest, r, e, rep):
    a = sample_frame(folder)[0]
    b = annotations(add_nss(a, solutions(folder)), r, e, dest)
    use = b[b.selected | b.nss_ref]
    cols = (
        "host_msun group M_orbital n_values prob20 selected days mass_mj nss_ref nss_period "
        "nss_mj published exo_tag working compiled compiled_clean compiled_pass"
    ).split()
    write(use[cols].reset_index(), "volume_screened_sources", dest)
    rolls, fits = [], []
    rng = np.random.default_rng(75223665)
    for code, screen in screens(b):
        for label, keep in (("OO", b.selected), ("NSS", b.nss_ref)):
            z = b.loc[
                keep & screen,
                [
                    "host_msun",
                    "sky",
                    "group",
                    "days",
                    "mass_mj",
                    "nss_period",
                    "nss_mj",
                    "working",
                    "published",
                    "prob20",
                ],
            ].copy()
            if label == "NSS":
                z["days"] = z.nss_period
                z["mass_mj"] = z.nss_mj
            z["central"] = band(z.days, z.host_msun, z.mass_mj) == "centre"
            for g in ("all", *GROUPS):
                d = z if g == "all" else z[z.group.eq(g)]
                total = keep if g == "all" else keep & b.group.eq(g)
                rolls.append(
                    dict(
                        pipeline=label,
                        screen=code,
                        group=g,
                        candidates=total.sum(),
                        n=len(d),
                        central=d.central.sum(),
                        published=d.published.sum(),
                        working=d.working.sum(),
                        HRD=d.prob20.notna().sum(),
                        below_half=d.prob20.lt(0.5).sum(),
                        above_90=d.prob20.ge(0.9).sum(),
                        within_both=(b.loc[d.index, "selected"] & b.loc[d.index, "nss_ref"]).sum(),
                    )
                )
            result = scaling(z, code, rng, rep) if len(z) else dict(case=code, n=0)
            result.update(pipeline=label)
            fits.append(result)
    write(rolls, "volume_screens", dest)
    write(fits, "volume_screen_scaling", dest)
    print(pd.DataFrame(fits)[["pipeline", "case", "n", "alpha", "ratio"]].to_string(index=False))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    p.add_argument("--prepare-only", action="store_true")
    a = p.parse_args()
    if a.fetch and not a.archive:
        p.error("Use --archive for the raw downloads")
    if a.archive:
        acquire(a.folder, a.archive, a.fetch)
    r, e = read(a.folder, a.out)
    if not a.prepare_only:
        report(a.folder, a.out, r, e, a.rep)


if __name__ == "__main__":
    main()
