"""Two observed pipelines on identical stars, including both astrometric parameterizations."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import GROUPS, BANDS, OUTPUT, band, write
from boundary import describe
from dr4_epochs import TABLES, archive_manifest
from frames import require
from overlap import invert
from peaks import multiple_modes
from volume import VOLUME, parent
from volume_catalogue import sample_frame

TABLE = [TABLES[k] for k in ("nss", "supp", "multi", "multis")]
ORDER = [0, 2, 1, 3]
COLS = (
    "source_id,solution_type,subtype,bit_index,gof,significance,flags,parallax,parallax_error,period,period_error,eccentricity,eccentricity_error,semi_major_axis,semi_major_axis_error,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,inclination,astrometric_n_good_obs_al"
).split(",")


def sql(table, extra, count, quarter=None):
    fields = "COUNT(*) AS n" if count else ",".join("n." + k for k in COLS)
    condition = (
        "n.a_thiele_innes IS NULL AND n.semi_major_axis IS NOT NULL"
        if extra
        else "n.a_thiele_innes IS NOT NULL"
    )
    if quarter is not None:
        lo, hi = (3 * quarter, 3 * quarter + 3) if quarter < 3 else (quarter, quarter + 1)
        condition += f" AND n.source_id >= {lo<<59} AND n.source_id < {hi<<59}"
    return (
        f"SELECT {fields} FROM gaiadr4.{table} AS n JOIN gaiadr4.gaia_source AS g "
        "ON n.source_id=g.source_id WHERE g.parallax >= 5 AND g.parallax_error > 0 "
        "AND g.parallax >= 10*g.parallax_error AND g.phot_g_mean_mag >= 6 "
        "AND g.phot_g_mean_mag < 15 AND g.bp_rp >= 0.3 AND g.bp_rp < 2.1 AND " + condition
    )


def refresh(base, folder, fetch):
    from download_dr4 import reply, completed, AIP
    import io

    p = base / "nssvol"
    p.mkdir(exist_ok=True, parents=True)
    ids = parent(folder).source_id
    frames, files, checks = [], [], []
    for extra in (False, True):
        prefix = "query_more_" if extra else "query_"
        pieces = [
            (j, q) for j in range(4) for q in ([0, 1, 2, 9, 10, 11] if extra and j == 0 else [None])
        ]
        for j, q in pieces:
            t = TABLE[j]
            suffix = "" if q is None else "_" + str(q)
            for count in (True, False):
                name = prefix + ("count" if count else "rows") + str(j) + suffix + ".csv"
                path = p / name
                if not path.exists() and fetch:
                    job = completed(
                        AIP + "tap/async",
                        dict(
                            REQUEST="doQuery",
                            LANG="ADQL",
                            FORMAT="csv",
                            QUERY=sql(t, extra, count, q),
                            MAXREC=100000,
                        ),
                    )
                    body = reply(job + "/results/result")
                else:
                    body = path.read_bytes()
                data = pd.read_csv(
                    io.BytesIO(body),
                    float_precision="round_trip",
                    dtype={"source_id": "int64", "subtype": str, "flags": "Int64"},
                )
                if count:
                    require(data.shape == (1, 1) and data.columns[0] == "n", "Bad NSS count")
                    expected = int(data.n.iloc[0])
                else:
                    require(
                        len(data) == expected and data.columns.tolist() == COLS,
                        "Short response " + name,
                    )
                    require(data.source_id.isin(ids).all(), "ESA and AIP Gaia IDs differ")
                    require(
                        data.a_thiele_innes.isna().eq(extra).all(), "Unexpected parameterization"
                    )
                    checks.append(
                        dict(
                            table=t,
                            complement=extra,
                            quarter=q,
                            n=expected,
                            rows=len(data),
                            hosts=data.source_id.nunique(),
                        )
                    )
                    if len(data):
                        data["catalogue"] = t
                        frames.append(data)
                if not path.exists():
                    path.write_bytes(body)
                files.append(path)
    d = pd.concat(frames, ignore_index=True).sort_values(
        ["source_id", "catalogue", "solution_type"]
    )
    require(not d.duplicated().any(), "Repeated identical NSS row")
    d.to_parquet(folder / "nss.parquet", index=False, compression="zstd", compression_level=7)
    pd.DataFrame(checks).to_csv(folder / "nss_counts.tsv", sep="\t", index=False)
    archive_manifest(files, base).to_csv(folder / "nss_raw.tsv", sep="\t", index=False)
    print(pd.DataFrame(checks).to_string(index=False))
    print(d.groupby(["catalogue", "solution_type"]).size(), flush=True)


def solutions(folder):
    d = pd.read_parquet(folder / "nss.parquet")
    check = pd.read_csv(folder / "nss_counts.tsv", sep="\t")
    require(
        len(check) == 13 and check.n.eq(check.rows).all() and check.n.sum() == len(d),
        "Wrong NSS census size",
    )
    valid = d.period.gt(0) & d.parallax.notna() & d.semi_major_axis.gt(0)
    t = d[valid].copy()
    t["order"] = t.catalogue.map(dict(zip(TABLE, ORDER)))
    require(t.order.notna().all(), "Unknown Gaia pipeline")
    # Higher significance breaks ties within a tier. No OpenOrbit period enters this choice.
    t = t.sort_values(
        ["source_id", "order", "significance", "solution_type"],
        ascending=[True, True, False, True],
        na_position="last",
    )
    return t


def choose(t, main_only=False):
    u = t[t.solution_type.str.startswith("Orbital") & t.parallax.gt(0)].copy()
    if main_only:
        u = u[u.order == 0]
    require(
        not u.duplicated(["source_id", "order", "significance", "solution_type"]).any(),
        "Unresolved tie in NSS ranking",
    )
    return u.drop_duplicates("source_id").set_index("source_id")


def add_nss(a, t, main_only=False):
    d = choose(t, main_only)
    z = d.reindex(a.index)
    cols = "catalogue solution_type period parallax semi_major_axis significance flags".split()
    y = a.join(z[cols].add_prefix("nss_"))
    y["nss_any"] = a.index.isin(t.source_id)
    y["nss_mj"] = np.nan
    b = y.nss_period.notna()
    f = (y.nss_semi_major_axis[b] / y.nss_parallax[b]) ** 3 / (y.nss_period[b] / 365.25) ** 2
    y.loc[b, "nss_mj"] = invert(f.to_numpy(), y.loc[b, "host_msun"].to_numpy())
    y["nss_candidate"] = y.nss_mj.ge(5) & y.nss_mj.lt(20)
    return y


def cases(d, main):
    ref = d.nss_candidate & d.nss_significance.ge(5.0)
    yield "sig5", d, ref
    yield "mass_only", d, d.nss_candidate
    yield "sig10", d, d.nss_candidate & d.nss_significance.ge(10.0)
    yield "sig5_flags0", d, ref & d.nss_flags.eq(0).fillna(False)
    yield "two_body_main", main, main.nss_candidate & main.nss_significance.ge(5.0)


def contingency(frame, left, right, name):
    rows = []
    for g in ("all", *GROUPS):
        use = np.ones(len(frame), dtype=bool) if g == "all" else frame.group.eq(g).to_numpy()
        a, b = [z.to_numpy(dtype=bool)[use] for z in (left, right)]
        row = dict(
            case=name,
            group=g,
            stars=len(a),
            OO=a.sum(),
            NSS=b.sum(),
            both=(a & b).sum(),
            oo_only=(a & ~b).sum(),
            nss_only=(~a & b).sum(),
            neither=(~a & ~b).sum(),
            union=(a | b).sum(),
        )
        rows.append(row)
    return rows


def empirical_rates(d, nss):
    """Publication probabilities on the identical stars, conditional only on observed strata."""
    from volume_catalogue import interval

    np.testing.assert_array_equal(nss.index, d.index)
    a = d.selected.to_numpy(dtype=bool)
    b = nss.to_numpy(dtype=bool)
    sky = d.sky.to_numpy(dtype=int)
    near = d.near.to_numpy(dtype=bool)
    st = d.group.to_numpy()
    result = []
    for distance, m in [("all", np.ones(len(d), bool)), ("near", near), ("far", ~near)]:
        for g in ("all", *GROUPS):
            base = m if g == "all" else m & (st == g)
            for outcome, hit, den in (
                ("both", a & b, base),
                ("oo_only", a & ~b, base),
                ("nss_only", ~a & b, base),
                ("neither", ~(a | b), base),
                ("either", a | b, base),
                ("oo_given_nss", a, base & b),
                ("nss_given_oo", b, base & a),
            ):
                k, n = (den & hit).sum(), den.sum()
                c = np.bincount(sky[den & hit], minlength=12)
                s = np.bincount(sky[den], minlength=12)
                require(len(s) == 12 and n > s.max(), "Insufficient sky coverage")
                omit = (k - c) / (n - s)
                lo, hi = interval(k, n)
                result.append(
                    dict(
                        distance=distance,
                        group=g,
                        outcome=outcome,
                        events=k,
                        denominator=n,
                        fraction=k / n,
                        lo=lo,
                        hi=hi,
                        omit_min=omit.min(),
                        omit_max=omit.max(),
                    )
                )
    return result


def summary_group(d, source):
    days, mass = ("days", "mass_mj") if source == "OO" else ("nss_period", "nss_mj")
    return pd.DataFrame(dict(host_msun=d.host_msun, days=d[days], mass_mj=d[mass], sky=d.sky))


def scaling(d, key, rng, rep):
    if d.groupby(pd.cut(d.host_msun, [0.59999, 0.8, 1.0, 1.40001], right=False)).size().min() < 8:
        return dict(case=key, n=len(d))
    row = describe(d.reset_index(), key, rng, rep)
    p = []
    for g, k in enumerate(GROUPS):
        x = d.days.to_numpy()[np.searchsorted([0.8, 1.0], d.host_msun, side="right") == g]
        if g != 1:
            p.append(multiple_modes(rng.choice(x, size=(rep, len(x)), replace=True)))
    row["ratio_lo"], row["ratio_hi"] = np.percentile(p[1] / p[0], [2.5, 97.5])
    return row


def crosscheck(folder, t, dest):
    from dr4_epochs import DIRECT

    h = parent(folder)
    require(t.source_id.isin(h.source_id).all(), "AIP parent out of range")
    key = ["source_id", "catalogue", "solution_type"]
    x = pd.read_csv(DIRECT / "nss.csv.gz", float_precision="round_trip")
    x = x[
        x.source_id.isin(h.source_id)
        & x.semi_major_axis.gt(0)
        & x.period.gt(0)
        & x.parallax.notna()
    ]
    left = x[key + ["period", "semi_major_axis"]]
    match = left.merge(t, on=key, how="left", suffixes=("_esa", ""))
    require(match.period.notna().all(), "Missing known ESA solution")
    match["rel"] = abs(match.period / match.period_esa - 1.0)
    best = match.sort_values("rel").drop_duplicates(key + ["period_esa"])
    require(len(best) == len(left) and best.rel.max() < 1.0e-6, "Changed independent NSS periods")
    A, B, F, G = [t[k + "_thiele_innes"] for k in ("a", "b", "f", "g")]
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    amplitude = np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0)))
    diff = abs(amplitude / t.semi_major_axis - 1.0)
    write(
        [
            dict(
                n=len(t),
                hosts=t.source_id.nunique(),
                overlap=len(left),
                max_period_relative=best.rel.max(),
                max_amplitude_relative=abs(
                    best.semi_major_axis / best.semi_major_axis_esa - 1
                ).max(),
                TI=diff.count(),
                TI_median_relative=diff.median(),
                TI_max_relative=diff.max(),
            )
        ],
        "volume_nss_check",
        dest,
    )
    use = h[h.eligible].set_index("source_id")
    r = t[t.source_id.isin(use.index)].copy()
    rows = []
    for key, v in r.groupby(["catalogue", "solution_type"]):
        rows.append(
            dict(
                table=key[0],
                solution_type=key[1],
                rows=len(v),
                sources=v.source_id.nunique(),
                positive_parallax=v.parallax.gt(0).sum(),
                above5=v.significance.ge(5).sum(),
            )
        )
    write(rows, "volume_nss_types", dest)
    q = add_nss(use, t)
    print(
        "Gaia astrometric",
        q.nss_any.sum(),
        "positive astrometry-only",
        q.nss_period.count(),
        "unfiltered dark masses",
        q.nss_candidate.sum(),
        flush=True,
    )
    print("Independent ESA check", len(left), best.rel.max(), flush=True)


def report(folder, t, dest, rep):
    source = sample_frame(folder)[0]
    x = source[source.eligible].copy()
    d = add_nss(x, t)
    main = add_nss(x, t, True)
    tables = contingency(d, d.admitted, d.nss_any, "any_orbit")
    shifts = []
    paired = []
    rng = np.random.default_rng(20122653)
    for key, z, nss in cases(d, main):
        tables.extend(contingency(z, z.selected, nss, key))
        b = z[nss & z.selected]
        v = summary_group(z[nss], "NSS")
        shifts.append(scaling(v, key, rng, rep))
        for g in ("all", *GROUPS):
            q = b if g == "all" else b[b.group.eq(g)]
            tol = abs(q.nss_period / q.days - 1.0)
            c = band(q.days, q.host_msun, q.mass_mj) == "centre"
            f = band(q.nss_period, q.host_msun, q.nss_mj) == "centre"
            paired.append(
                dict(
                    case=key,
                    group=g,
                    both=len(q),
                    agree5=tol.le(0.05).sum(),
                    agree20=tol.le(0.20).sum(),
                    median_abs_difference=tol.median(),
                    oo_centre=c.sum(),
                    nss_centre=f.sum(),
                    gained=(~c & f).sum(),
                    lost=(c & ~f).sum(),
                )
            )
        if key == "sig5":
            cols = (
                "sky group host_msun parallax selected days mass_mj nss_any nss_period nss_mj "
                "nss_catalogue nss_solution_type nss_significance nss_flags"
            ).split()
            catalog = z.loc[z.selected | nss, cols].copy()
            catalog["nss_selected"] = nss.reindex(catalog.index).astype(bool)
            write(catalog.reset_index(), "volume_nss_pairs", dest)
            write(empirical_rates(z, nss), "volume_nss_probabilities", dest)
            for scope, frame in [
                ("both", b),
                ("within20", b[abs(b.nss_period / b.days - 1) <= 0.2]),
            ]:
                for provider in ("OO", "NSS"):
                    shifts.append(
                        scaling(summary_group(frame, provider), scope + "_" + provider, rng, rep)
                    )
    write(tables, "volume_nss_overlap", dest)
    write(paired, "volume_nss_agreement", dest)
    write(shifts, "volume_nss_scaling", dest)
    print(pd.DataFrame(tables).query("group=='all'").to_string(index=False))
    print(pd.DataFrame(shifts)[["case", "n", "ratio", "alpha"]].to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare-only", action="store_true")
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    args = p.parse_args()
    if args.fetch and not args.archive:
        p.error("Give a fresh --archive folder for raw NSS downloads")
    if args.archive:
        refresh(args.archive, args.folder, args.fetch)
    table = solutions(args.folder)
    crosscheck(args.folder, table, args.out)
    if not args.prepare_only:
        report(args.folder, table, args.out, args.rep)
