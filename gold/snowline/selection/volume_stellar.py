"""Stellar-mass sensitivity on the full measured sky selection, including non-entries."""
import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, P0, band, groups, require, write
from boundary import describe
from dr4_epochs import archive_manifest, DIRECT
from native import MJ
from overlap import invert
from peaks import multiple_modes
from star_checks import ap
from volume import VOLUME, parent
from volume_catalogue import sample_frame


def query(face, piece=0, parts=1):
    lo, hi = (((face * parts + item) << 59) // parts for item in (piece, piece + 1))
    return (
        "SELECT g.source_id,g.ruwe,x.mass_flame,x.mass_flame_lower,x.mass_flame_upper,"
        "x.flags_flame,x.evolstage_flame,x.ag_gspphot,x.lum_flame,"
        "r.mass_flame_spec,r.mass_flame_spec_lower,r.mass_flame_spec_upper,"
        "r.flags_flame_spec,r.evolstage_flame_spec FROM gaiadr4.gaia_source AS g "
        "LEFT OUTER JOIN gaiadr4.ap_xp AS x ON x.source_id=g.source_id "
        "LEFT OUTER JOIN gaiadr4.ap_rvs AS r ON r.source_id=g.source_id "
        f"WHERE g.source_id >= {lo} AND g.source_id < {hi} "
        "AND g.parallax >= 5 AND g.parallax_error > 0 AND g.parallax >= 10*g.parallax_error "
        "AND g.phot_g_mean_mag >= 6 AND g.phot_g_mean_mag < 15 AND g.bp_rp >= 0.3 AND g.bp_rp < 2.1"
    )


def acquire(root, folder, fetch):
    from volume import async_rows

    raw = root / "stellar"
    raw.mkdir(exist_ok=True, parents=True)
    p = parent(folder)
    tabs, files = [], []

    def piece(i, j, parts, ids):
        # A few anonymous jobs time out at 60 seconds. If necessary, retrieve
        # disjoint halves and check the exact source list within each half.
        name = f"s{i}.csv" if parts == 1 else f"s{i}_{j}_{parts}.csv"
        dest = raw / name
        body = b""
        if dest.exists():
            body = dest.read_bytes()
        elif fetch:
            try:
                body = async_rows(query(i, j, parts))
            except (OSError, ValueError, TimeoutError):
                pass
        if body:
            try:
                f = pd.read_csv(
                    io.BytesIO(body),
                    float_precision="round_trip",
                    dtype={"source_id": "int64", "flags_flame": str, "flags_flame_spec": str},
                )
            except (ValueError, pd.errors.ParserError):
                f = pd.DataFrame()
            if "source_id" in f and f.source_id.is_unique and set(f.source_id) == set(ids):
                if not dest.exists():
                    dest.write_bytes(body)
                return [(dest, f)]
        if parts >= 16:
            raise RuntimeError(f"No complete FLAME result in sky cell {i}, part {j}/{parts}")
        mid = ((i * 2 * parts + 2 * j + 1) << 59) // (2 * parts)
        return piece(i, 2 * j, 2 * parts, ids[ids.lt(mid)]) + piece(
            i, 2 * j + 1, 2 * parts, ids[ids.ge(mid)]
        )

    for i in range(12):
        ids = p.loc[p.sky == i, "source_id"]
        for path, tab in piece(i, 0, 1, ids):
            files.append(path)
            tabs.append(tab)
    d = pd.concat(tabs, ignore_index=True).sort_values("source_id")
    d.to_parquet(folder / "stellar.parquet", index=False, compression="zstd", compression_level=9)
    archive_manifest(files, root).to_csv(folder / "stellar_raw.tsv", sep="\t", index=False)


def stellar(folder=VOLUME):
    return pd.read_parquet(folder / "stellar.parquet").set_index("source_id")


def coverage(h, s, dest):
    require(
        h.index.is_unique and s.index.is_unique and set(h.index) == set(s.index),
        "Stellar source list differs from parent",
    )
    # The small source-by-source XP/RVS extract was retrieved in separate ID queries.
    ref = ap(DIRECT)
    common = ref.index.intersection(s.index)
    records = []
    for label, suffix in (("XP", ""), ("RVS", "_spec")):
        col = "mass_flame" + suffix
        m = s.loc[common, col]
        np.testing.assert_allclose(m, ref.loc[common, col], rtol=1.0e-7, equal_nan=True)
        flags = s["flags_flame" + suffix]
        snr = flags.str.fullmatch("00.0", na=False)
        require(flags.dropna().str.fullmatch("[0-9]{4}").all(), "Malformed FLAME flags")
        for case, index in [
            ("all", h.index),
            ("primary", h.index[h.eligible]),
            *[(g, h.index[h.eligible & h.group.eq(g)]) for g in GROUPS],
        ]:
            z = s.loc[index, col]
            v = z.dropna()
            f = v / h.loc[v.index, "host_msun"] - 1.0
            records.append(
                dict(
                    provider=label,
                    sample=case,
                    stars=len(index),
                    present=len(v),
                    missing=z.isna().sum(),
                    overlap_check=m.count(),
                    high_snr=snr.loc[v.index].sum(),
                    caution=flags.loc[v.index].str[2].isin(("1", "3")).sum(),
                    p16=f.quantile(0.16),
                    median=f.median(),
                    p84=f.quantile(0.84),
                    in_range=v.between(0.6, 1.4).sum(),
                )
            )
    write(records, "volume_stellar_coverage", dest)
    print(pd.DataFrame(records).query("sample=='primary'").to_string(index=False), flush=True)


def variants(a, s, label, suffix):
    """The colour cut always refers to the same locus at the same observed absolute G."""
    mass = s["mass_flame" + suffix].reindex(a.index)
    flags = s["flags_flame" + suffix].reindex(a.index)
    use = mass.between(0.6, 1.4) & a.colour_delta.abs().le(0.15)
    high = flags.str.fullmatch("00.0", na=False)
    fallback = mass.where(mass.gt(0), a.host_msun)
    both = use & a.eligible
    yield label + "_paired_original", both, a.host_msun, True
    yield label + "_paired_changed", both, mass, True
    yield label + "_recut", use, mass, False
    yield label + "_high_snr", use & high, mass, False
    yield label + "_fallback", fallback.between(0.6, 1.4) & a.colour_delta.abs().le(
        0.15
    ), fallback, False


def dark(a, ids, m, paired):
    """Recompute companion mass at fixed orbit and retain the source index."""
    keep = (a.selected if paired else a.unflagged) & ids
    z = a.loc[keep, ["sky", "days", "group", "mass_function_msun", "host_msun", "mass_mj"]].copy()
    z["previous"] = z.group
    z["host_msun"] = m.loc[z.index]
    z["mass_mj"] = invert(z.mass_function_msun.to_numpy(), z.host_msun.to_numpy())
    z["group"] = groups(z.host_msun)
    if not paired:
        z = z[z.mass_mj.ge(5) & z.mass_mj.lt(20)].copy()
    z["central"] = band(z.days, z.host_msun, z.mass_mj) == "centre"
    return z


def irradiance(z, s, key):
    """At fixed flux, radius relative to the Sun is the square root of luminosity."""
    data = z.join(s[["lum_flame"]])
    d = data[data.lum_flame.gt(0)].copy()
    base = P0 / np.sqrt(d.host_msun + d.mass_mj / MJ)
    linear = base * d.host_msun ** 1.5
    flux = base * d.lum_flame ** 0.75
    rows = []
    for g in ("all", *GROUPS):
        idx = d.index if g == "all" else d.index[d.group.eq(g)]
        if len(idx) < 8:
            continue
        p = d.loc[idx, "days"].to_numpy()
        row = dict(
            case=key,
            group=g,
            n=len(p),
            observed=multiple_modes(p[None, :])[0],
            luminosity=s.loc[idx, "lum_flame"].median(),
        )
        for label, prediction in [
            ("linear", linear.loc[idx]),
            ("flux", flux.loc[idx]),
            ("fixed", np.full(len(idx), P0)),
        ]:
            x = np.asarray(prediction)
            rid = np.log10(p / x) * (2.0 / 3)
            row[label + "_central"] = int(((rid >= -0.075) & (rid < 0.075)).sum())
            row[label + "_median_days"] = np.median(x)
            row[label + "_median_offset_dex"] = np.median(rid)
        rows.append(row)
    return rows


def report(a, s, dest, rep):
    rows, cells, flux = [], [], []
    origin = a.index[a.eligible & a.selected]
    rng = np.random.default_rng(761223)
    for label, suffix in (("XP", ""), ("RVS", "_spec")):
        pairs = None
        for key, frame, mass, paired in variants(a, s, label, suffix):
            z = dark(a, frame, mass, paired)
            if paired:
                if pairs is None:
                    pairs = z.index
                require(z.index.equals(pairs), "Changed paired identity")
            if label == "XP" and key in ("XP_paired_original", "XP_paired_changed", "XP_recut"):
                flux.extend(irradiance(z, s, key))
            row = dict(
                case=key,
                parent=frame.sum(),
                n=len(z),
                common=len(z.index.intersection(origin)),
                joined=len(z.index.difference(origin)),
                left=len(origin.difference(z.index)),
                changed_group=z.group.ne(z.previous).sum(),
                outside_companion=(~z.mass_mj.ge(5) | z.mass_mj.ge(20)).sum(),
                fallback=s.loc[z.index, "mass_flame" + suffix].isna().sum(),
            )
            modes = []
            group = groups(mass[frame])
            for g in GROUPS:
                w = z.loc[z.group.eq(g)]
                n = int((group == g).sum())
                item = dict(
                    case=key,
                    group=g,
                    stars=n,
                    n=len(w),
                    central=w.central.sum(),
                    median_host=w.host_msun.median(),
                )
                if not paired:
                    item["per_10000"] = 1.0e4 * len(w) / n
                if len(w) >= 8:
                    v = w.days.to_numpy()
                    item["mode"] = multiple_modes(v[None, :])[0]
                    mode = multiple_modes(rng.choice(v, (rep, len(v)), replace=True))
                    item["lo"], item["hi"] = np.percentile(mode, [2.5, 97.5])
                    modes.append(mode)
                cells.append(item)
            if len(modes) == 3:
                row.update(describe(z.reset_index(), key, rng, rep))
                row["ratio_lo"], row["ratio_hi"] = np.percentile(modes[2] / modes[0], [2.5, 97.5])
            rows.append(row)
            print(key, len(z), row.get("ratio"), flush=True)
    write(rows, "volume_stellar_scaling", dest)
    write(cells, "volume_stellar_census", dest)
    write(flux, "volume_flux", dest)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare-only", action="store_true")
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    args = p.parse_args()
    if args.fetch and not args.archive:
        p.error("Use --archive to store raw data")
    if args.archive:
        acquire(args.archive, args.folder, args.fetch)
    s = stellar(args.folder)
    h = parent(args.folder).set_index("source_id")
    coverage(h, s, args.out)
    if not args.prepare_only:
        report(sample_frame(args.folder)[0], s, args.out, args.rep)


if __name__ == "__main__":
    main()
