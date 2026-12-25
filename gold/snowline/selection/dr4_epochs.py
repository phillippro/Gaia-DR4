"""Reduce DR4 AIP VOTables with the OpenOrbit CCD cuts and attach ESA metadata.

No proxy row contributes a measurement.  Only the source list, upstream masses,
distances and the integer star key are shared with the nearby-star experiment.
"""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from frames import INPUT, require

DIRECT = INPUT / "dr4"
SETS = ("field", "target", "validation")
TABLES = {
    "meta": "gaia_source",
    "nss": "nss_two_body_orbit",
    "supp": "nss_two_body_orbit_supp",
    "multi": "nss_multiple_orbits",
    "multis": "nss_multiple_orbits_supp",
}
EPOCH_KEYS = ("t_ast_yr", "psi", "plx_factor", "ast_obs", "ast_err", "transit_id")
EPOCH_NAMES = ("t", "psi", "pf", "y", "error", "transit_id")
BOOL = {
    "True": True,
    "False": False,
    "1": True,
    "0": False,
    "T": True,
    "F": False,
    "None": None,
    "?": None,
    "": None,
    "null": None,
}
MISSING = (None, "", "None", "?", "nan", "null", "NULL")


def sources():
    active = pd.read_csv(
        INPUT / "hosts.tsv", sep="\t", dtype={"region": str}, float_precision="round_trip"
    )
    active = active[active.design != "hip"].copy()
    extra = pd.read_csv(
        INPUT / "validation_hosts.csv.gz", dtype={"region": str}, float_precision="round_trip"
    ).sort_values("source_id")
    extra = extra.rename(columns={"m1_msun": "host_msun", "n": "n_target"})
    extra["star"] = np.arange(len(extra)) + active.star.max() + 1
    extra["design"] = "field"
    extra["sky"] = extra.source_id // (1 << 59)
    active["sample"] = active.design
    extra["sample"] = "validation"
    cols = "star design source_id region sky n_target host_msun distance_pc sample".split()
    h = pd.concat([a[cols] for a in (active, extra)], ignore_index=True).set_index("source_id")
    require(
        len(h) == 1760 and h.index.is_unique and np.array_equal(h.star, np.arange(1164, 2924)),
        "Bad DR4 source list",
    )
    return h


def checksum(p):
    h = sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(2 ** 20), b""):
            h.update(chunk)
    return h.hexdigest()


def convert(x):
    """Only parse fields entering the public AL reduction. Preserve integer transit IDs."""
    values = dict(transit_id=int(x["transit_id"]))
    for k in ("multipeak", "blended"):
        values[k] = BOOL[x[k] or ""]
    for k in ("parallax_factor_al", "obs_time_bary_corr"):
        values[k] = np.nan if x[k] in MISSING else float(x[k])
    for k in (
        "used_by_agis_al",
        "ccd_proc_flags",
        "gates",
        "centroid_pos_al",
        "centroid_pos_error_al",
        "obs_time_tcb",
        "scan_pos_angle",
    ):
        if x[k] in MISSING:
            values[k] = None
            continue
        items = x[k].split()
        if len(items) != 10:
            raise ValueError("Expected 10 CCDs for %s, got %s" % (k, items))
        if k == "used_by_agis_al":
            values[k] = [BOOL[v] for v in items]
        elif k in ("ccd_proc_flags", "gates"):
            values[k] = [None if v in MISSING else int(v) for v in items]
        else:
            values[k] = [np.nan if v in MISSING else float(v) for v in items]
    return values


def read_votable(path):
    """Use TABLEDATA text because the mirror encodes unknown booleans as 'None'."""
    names = []
    by_id = defaultdict(list)
    for _, el in ET.iterparse(path, events=("end",)):
        tag = el.tag.split("}")[-1]
        if tag == "FIELD":
            names.append(el.get("name"))
        elif tag == "TR":
            if len(names) != len(el):
                raise ValueError("Truncated row")
            # Keep only required text while grouping interleaved sources.
            x = {
                name: cell.text
                for name, cell in zip(names, el)
                if name
                in {
                    "source_id",
                    "transit_id",
                    "multipeak",
                    "blended",
                    "parallax_factor_al",
                    "obs_time_bary_corr",
                    "used_by_agis_al",
                    "ccd_proc_flags",
                    "gates",
                    "centroid_pos_al",
                    "centroid_pos_error_al",
                    "obs_time_tcb",
                    "scan_pos_angle",
                }
            }
            by_id[int(x.pop("source_id"))].append(x)
            el.clear()
        elif tag == "INFO" and el.get("name") == "QUERY_STATUS" and el.get("value") != "OK":
            raise ValueError(el.text or "Failed or truncated VOTable")
    require(len(by_id) > 0, "No epoch records in VOTable")
    return by_id


def metadata(folder, key):
    files = sorted(folder.glob(key + "[0-9]*.csv"))
    require(files, "No " + key + " files")
    df = pd.concat(
        [
            pd.read_csv(
                p,
                float_precision="round_trip",
                dtype={"source_id": "int64", "flags": "Int64", "bit_index": "Int64"},
            )
            for p in files
        ],
        ignore_index=True,
    )
    require(len(df.columns) > 5 and "source_id" in df, "Missing DR4 table columns")
    if key == "meta":
        require(df.source_id.is_unique, "Duplicate gaia_source row")
        # Losslessly recover Gaia float32 values from the ESA CSV rendering.
        for name in (
            "phot_g_mean_mag",
            "bp_rp",
            "radial_velocity",
            "radial_velocity_error",
            "parallax_error",
            "ruwe",
            "ipd_gof_harmonic_amplitude",
        ):
            df[name] = df[name].astype("float32").astype(float)
    return df, files


def archive_manifest(files, base):
    return pd.DataFrame(
        [
            dict(file=str(p.relative_to(base)), sha256=checksum(p), size=p.stat().st_size)
            for p in sorted(files)
        ]
    )


def compress(table, path):
    table.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})


def reduce(base, tag, dest, hosts=None):
    import gaiamock.dr4 as dr

    folder = base / tag
    h = sources().query("sample==@tag") if hosts is None else hosts
    meta, files = metadata(folder, "meta")
    require(set(meta.source_id) == set(h.index), "Wrong Gaia source list")
    gs = meta.set_index("source_id").loc[h.index]
    vot = sorted(folder.glob("delivery*.vot"))
    require(vot, "Missing AIP data")
    rows = defaultdict(list)
    for p in vot:
        for sid, records in read_votable(p).items():
            rows[sid].extend(records)
    require(set(rows) == set(h.index), "AIP epoch source list changed")
    out = []
    checks = []
    for i, sid in enumerate(h.index):
        g = gs.loc[sid]
        tab = rows.pop(sid)
        z = dr.reduce_epoch_astrometry(map(convert, tab), gate4=g.phot_g_mean_mag < dr.GATE4_G_MAX)
        n = len(z["t_ast_yr"])
        expected = h.at[sid, "n_target"]
        # The blind nearby sample must keep the low-coverage stars. The native
        # triage returns insufficient_coverage below 13 visits or 12 visibility periods.
        if tag not in ("sky_a", "sky_b"):
            require(n >= 13, "Insufficient visits for " + str(sid))
        a = pd.DataFrame({k: z[j] for k, j in zip(EPOCH_NAMES, EPOCH_KEYS)})
        a["source_id"] = np.int64(sid)
        out.append(a)
        checks.append(
            dict(
                source_id=int(sid),
                n=n,
                n_ref=expected,
                raw_rows=len(tab),
                unique_visits=sum(z["reasons"].values()),
                gate4_ccd=z["n_gate4_ccds"],
                clipped_ccd=z["n_clipped_ccds"],
                reasons=json.dumps(z["reasons"], sort_keys=True),
            )
        )
        if i % 100 == 0:
            print(tag, i + 1, n, "reference", expected, flush=True)
    count = pd.DataFrame(checks)
    a = pd.concat(out, ignore_index=True)
    require(not a.duplicated(["source_id", "transit_id"]).any(), "Duplicate transit")
    dest.mkdir(exist_ok=True, parents=True)
    compress(gs.reset_index(), dest / (tag + "_source.csv.gz"))
    compress(count, dest / (tag + "_counts.csv.gz"))
    a.to_parquet(
        dest / (tag + "_epochs.parquet"), index=False, compression="zstd", compression_level=8
    )
    archive_manifest(files + vot, base).to_csv(dest / (tag + "_raw.tsv"), sep="\t", index=False)
    diff = count[(count.n_ref > 0) & (count.n != count.n_ref)]
    print(
        tag,
        len(h),
        "sources",
        count.raw_rows.sum(),
        "rows",
        len(a),
        "accepted transits",
        len(diff),
        "discrepant counts",
    )
    if len(diff):
        print(diff.head().to_string(index=False))


def nss(base, dest):
    h = sources()
    tables = []
    files = []
    for tag in SETS:
        for key in ("nss", "supp", "multi", "multis"):
            df, paths = metadata(base / tag, key)
            require(
                set(df.source_id).issubset(h.query("sample==@tag").index), "Unexpected NSS source"
            )
            df["catalogue"] = TABLES[key]
            files.extend(paths)
            tables.append(df)
    tab = pd.concat(tables, ignore_index=True).sort_values(
        ["source_id", "catalogue", "solution_type"]
    )
    require(not tab.duplicated().any(), "Duplicated NSS row")
    compress(tab, dest / "nss.csv.gz")
    archive_manifest(files, base).to_csv(dest / "nss_raw.tsv", sep="\t", index=False)
    print(tab.groupby(["catalogue", "solution_type"]).size())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag", choices=(*SETS, "nss", "all"))
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--out", default=DIRECT, type=Path)
    args = p.parse_args()
    for tag in SETS:
        if args.tag in (tag, "all"):
            reduce(args.archive, tag, args.out)
    if args.tag in ("nss", "all"):
        nss(args.archive, args.out)
