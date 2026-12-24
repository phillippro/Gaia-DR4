"""Inputs, provenance and quality checks for the HD 41004 paper.

Run from paper/. The analysis uses public target data. Historical workspace
snapshots enter only an optional cross-check and are never concatenated.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import zipfile

import numpy as np

ROOT = Path(__file__).resolve().parent
C = ROOT.parent / "continuation"
sys.path.insert(0, str(C))
import binary as b
import pairs
import gaia_windows as gw

TARGET = "4794830231453653888"
INPUT = ROOT / "work" / "inputs"
OUT = ROOT / "data"
CACHE = ROOT / "work" / "cache"
FILES = json.loads((ROOT / "sources.json").read_text())
RVFILES = ("UID_0028393_RVC_003.tbl", "UID_0152734_RVC_003.tbl")
for folder in (OUT, CACHE, INPUT):
    folder.mkdir(parents=True, exist_ok=True)


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read(name, default=OUT):
    with (default / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def csv_ids(path):
    return [r["source_id"] for r in csv_rows(path)]


HISTORY = {
    "001": ("2002A&A...392..215S", 86, "BJD"),
    "002": ("2003A&A...404..775Z", 103, "JD"),
    "003": ("2004A&A...426..695Z", 149, "JD"),
}


def ipac(path, star, version="003"):
    ref, count, time = HISTORY[version]
    raw = path.read_text(encoding="ascii")
    head = dict(re.findall(r'^\\(\w+)\s*=\s*"([^"]*)"', raw, flags=re.M))
    required = dict(
        STAR_ID="HD 41004" + star,
        BIBCODE=ref,
        NUMBER_OF_POINTS=str(count),
        TIME_REFERENCE_FRAME=time,
        DATE_UNITS="days",
        VALUE_UNITS="m/s",
        INSTRUMENT="CORALIE",
    )
    if any(head.get(k) != v for k, v in required.items()):
        raise ValueError(f"unexpected stellar id, release or units: {path}")
    columns = [s for s in raw.splitlines() if s.startswith("|")]
    if (
        not columns
        or columns[0].replace(" ", "") != f"|{time}|Radial_Velocity|Radial_Velocity_Uncertainty|"
    ):
        raise ValueError("unexpected velocity columns")
    data = np.loadtxt([s for s in raw.splitlines() if s.strip() and s[0] not in "\\|"])
    if (
        data.shape != (count, 3)
        or not np.all(np.isfinite(data))
        or not np.all(np.diff(data[:, 0]) > 0)
    ):
        raise ValueError(f"require {count} ordered unique velocity epochs")
    if not np.all((data[:, 1] > 20000) & (data[:, 1] < 65000)) or np.any(data[:, 2] <= 0):
        raise ValueError("velocity scale or uncertainty error")
    return data


def velocities(folder=INPUT):
    A, B = [ipac(folder / name, star) for name, star in zip(RVFILES, "AB")]
    if not np.array_equal(A[:, 0], B[:, 0]):
        raise ValueError("do not pair velocities by position alone")
    return A[:, 0], A[:, 1], B[:, 1], A[:, 2], B[:, 2]


def check_rvs(old=None):
    t, a, vb, sa, sb = velocities()
    other = pairs.secondary(t, vb)
    info = dict(
        paired=len(t),
        nights=len(np.unique(np.floor(t))),
        first_jd=t.min(),
        last_jd=t.max(),
        span_days=np.ptp(t),
        sigma_A=list(np.unique(sa)),
        sigma_B=list(np.unique(sb)),
        max_gap_days=np.diff(t).max(),
        gaps_over_100_days=np.c_[t[:-1], t[1:]][np.diff(t) > 100].tolist(),
        B_period_d=other[0],
        B_e=other[1],
        B_K_mps=other[4],
        simultaneous=pairs.transfer(t, a, vb / 1000, 103),
        within_nights={
            k: pairs.within_night(a[sl], vb[sl] / 1000, np.floor(t[sl]))
            for k, sl in [
                ("all", slice(None)),
                ("early", slice(None, 103)),
                ("later", slice(103, None)),
            ]
        },
    )
    b.save_json(OUT / "velocities.json", info)
    print(json.dumps(info, indent=1))
    if old:
        (ta, ya), (tb, yb), _ = b.load(old)
        if not np.array_equal(ta, t) or not np.array_equal(tb, t[:103]):
            raise ValueError("old dates mismatch")
        np.testing.assert_allclose(a, ya, rtol=0, atol=1e-6)
        np.testing.assert_allclose(vb[:103], yb, rtol=0, atol=1e-6)
        audit = dict(
            A=len(ta),
            B=len(tb),
            max_A_diff_mps=float(max(abs(a - ya))),
            max_B_diff_mps=float(max(abs(vb[:103] - yb))),
            extra_B=len(t) - len(tb),
            historical_sha256=b.provenance([old / f for f in b.FILES[:2]]),
        )
        b.save_json(OUT / "historical_match.json", audit)


def controls():
    """Rank with target G and BP-RP as released. No fit statistics enter the split."""
    target = csv_rows(INPUT / "source.csv")
    if len(target) != 1 or target[0]["source_id"] != TARGET:
        raise ValueError("wrong catalogue target")
    target = target[0]
    candidates = csv_rows(INPUT / "control_candidates.csv")
    flags = {r["source_id"]: r for r in csv_rows(INPUT / "control_flags.csv")}
    neighbours = csv_rows(INPUT / "companions.csv")

    def distance(row):
        return sum(
            ((float(row[k]) - float(target[k])) / u) ** 2
            for k, u in [("phot_g_mean_mag", 0.30), ("bp_rp", 0.10)]
        )

    good = []
    for r in candidates:
        if r["phot_variable_flag"] != "NON_VARIABLE" or int(r["astrometric_n_good_obs_al"]) < 300:
            continue
        f = flags[r["source_id"]]
        if f["non_single_star"] != "0" or f["sea_env_flag"] not in ("0", ""):
            continue
        if any(f[k] != "true" for k in ("has_epoch_image", "has_epoch_astrometry")):
            continue
        good.append(r)
    ranked = sorted(good, key=lambda r: (distance(r), r["source_id"]))[:26]
    ret = []
    for r in ranked:
        sid = r["source_id"]
        hits = {n["neighbor"] for n in neighbours if n["candidate"] == sid}
        if sid not in hits:
            raise ValueError("control cone missing central star")
        if hits != {sid}:
            continue
        rank = len(ret) + 1
        ret.append(
            dict(
                rank=rank,
                source_id=sid,
                role="holdout" if rank % 3 == 0 else "train",
                G=r["phot_g_mean_mag"],
                bp_rp=r["bp_rp"],
                ruwe=r["ruwe"],
                rank_metric=distance(r) ** 0.5,
            )
        )
    ids = [
        sid
        for key, rec in FILES.items()
        if key.endswith("EPOCH_IMAGE.zip")
        for sid in rec["source_ids"]
    ]
    if [r["source_id"] for r in ret] != ids or len(set(ids)) != 24:
        raise ValueError("control selection changed. Check the archive version")
    return ret


def archived_records(path, ids):
    """Read the CSV members in memory, without unpacking archive paths."""
    found = set()
    with zipfile.ZipFile(path) as z:
        for item in z.infolist():
            if not item.filename.endswith(".csv"):
                continue
            if item.file_size > 12000000:
                raise ValueError("unexpected product size")
            with z.open(item) as f:
                for r in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")):
                    if r["source_id"] not in ids:
                        raise ValueError("unrequested source")
                    found.add(r["source_id"])
                    yield r
    if found != set(ids):
        raise ValueError(f"missing requested control(s) {set(ids)-found}")


def speckle(path=INPUT / "soar_all.tar.gz"):
    """Select only this pair. Read the table in memory, never extract files."""
    rows = []
    with tarfile.open(path, mode="r:gz") as archive:
        tab = archive.getmember("datdouble.txt")
        if not tab.isfile() or tab.size > 25000000:
            raise ValueError("check SOAR archive")
        with archive.extractfile(tab) as f:
            for line in f:
                if not line.startswith(b"05598-4814 "):
                    continue
                a = line.decode("ascii").split()
                if a[1:5] != ["HDS", "814", "HIP", "28393"]:
                    raise ValueError("verify identity of pair")
                # Epoch in Julian years, PA from north through east,
                # separation in arcsec, internal errors in mas. No O-C columns.
                year = float(a[7])
                rows.append(
                    dict(
                        year=year,
                        jd=2451545.0 + b.YEAR * (year - 2000),
                        band=a[8],
                        cubes=int(a[9]),
                        pa_deg=float(a[10]),
                        tangential_mas=float(a[11]),
                        sep_mas=1000 * float(a[12]),
                        radial_mas=float(a[13]),
                        delta_mag=float(a[14]),
                        flag=a[15],
                    )
                )
    if (
        len(rows) != 11
        or rows[-1]["year"] != 2024.7045
        or any(not (190 < r["sep_mas"] < 400 and 140 < r["pa_deg"] < 175) for r in rows)
    ):
        raise ValueError("review updated SOAR compilation before rerunning")
    return rows


def verify_file(path, key):
    if key.startswith("UID_") and key.endswith(".tbl"):
        version = key.split("_")[-1][:3]
        latest = key.replace("RVC_" + version, "RVC_003")
        ipac(path, "AB"[RVFILES.index(latest)], version)
    elif key == "soar_all.tar.gz":
        speckle(path)
    elif key.endswith(".zip"):
        ids = FILES[key]["source_ids"]
        unique = set()
        for row in archived_records(path, ids):
            tid = row["source_id"], row["transit_id"]
            if tid in unique:
                raise ValueError("duplicate observation")
            unique.add(tid)
    elif key in (
        "images.csv",
        "astrometry.csv",
        "flags.csv",
        "source.csv",
        "epoch_photometry.csv",
        "epoch_rvs.csv",
    ):
        if set(csv_ids(path)) != {TARGET}:
            raise ValueError("wrong target in " + key)
    elif not csv_rows(path):
        raise ValueError("empty catalogue query")


def fetch(keys):
    for key in keys:
        dest = INPUT / key
        if not dest.exists():
            new = dest.with_suffix(dest.suffix + ".part")
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "2",
                    "--connect-timeout",
                    "20",
                    "--max-time",
                    "1200",
                    "--max-filesize",
                    "40000000",
                    "-o",
                    str(new),
                    FILES[key]["url"],
                ],
                check=True,
            )
            verify_file(new, key)
            new.replace(dest)
        verify_file(dest, key)
        print(key, "verified", flush=True)


def manifest():
    rows = []
    for key, entry in FILES.items():
        path = INPUT / key
        verify_file(path, key)
        rows.append(
            dict(
                file=key,
                bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
    b.write_table(OUT / "raw_sha256.tsv", rows)


def environment():
    """Check the adopted pilot separation independently in the Gaia DR4 cone."""
    cone = {r["source_id"]: r for r in csv_rows(INPUT / "cone.csv")}
    a, other = cone[TARGET], cone["4794830231453653891"]
    flags = csv_rows(INPUT / "flags.csv")
    if len(flags) != 1 or flags[0]["source_id"] != TARGET:
        raise ValueError("unexpected DR4 flags")
    if any(
        float(r["ref_epoch"]) != 2017.5 or r["astrometry_origin"] != "gaia_source_environment"
        for r in (a, other)
    ):
        raise ValueError("catalogue epoch or processing changed")
    diff = lambda k: float(other[k]) - float(a[k])
    pos = [diff("ra") * 3.6e6 * np.cos(np.radians(float(a["dec"]))), diff("dec") * 3.6e6]
    pm = [diff("pmra"), diff("pmdec")]
    np.testing.assert_allclose(pos + pm, [104.382, -252.513, 3.575, 12.179], atol=0.00051, rtol=0)
    return dict(
        A=TARGET,
        A_non_single_star=int(flags[0]["non_single_star"]),
        B=other["source_id"],
        epoch=2017.5,
        separation_east_north_mas=pos,
        projected_mas=np.hypot(*pos),
        pm_difference_masyr=pm,
        parallax_A_mas=float(a["parallax"]),
        G_A=float(a["phot_g_mean_mag"]),
        G_B=float(other["phot_g_mean_mag"]),
        implied_light_ratio_G=10 ** (-0.4 * diff("phot_g_mean_mag")),
        B_unreliable_astrometry=other["unreliable_astrometry"] == "true",
        B_unreliable_G=other["unreliable_g_photometry"] == "true",
    )


def audit():
    b.save_json(OUT / "environment.json", environment())
    b.write_table(OUT / "soar.tsv", speckle())
    b.write_table(OUT / "control_selection.tsv", controls())
    ip, ap = INPUT / "images.csv", INPUT / "astrometry.csv"
    im = gw.read_csv(ip, (*gw.AF_COLUMNS, "g_class", "ccd_row", "af19_samples"))
    ast = gw.read_csv(ap, (*gw.AST_COLUMNS, "obs_time_bary_corr", "parallax_factor_al"))
    kept, counts, missed = gw.select(im, ast)
    if any(counts[k] != n for k, n in gw.PILOT.items()):
        raise ValueError(f"pilot counts not reproduced: {counts}")
    b.save_json(
        OUT / "target_selection.json",
        dict(
            counts=counts,
            exclusions=missed,
            source_id=TARGET,
            padded_row4=sum(
                r["g_class"] == "0"
                and r["ccd_row"] == "4"
                and len(gw.tokens(r["af19_samples"])) == 1836
                for r in im.values()
            ),
            first_bjd_tcb=kept[0]["bjd_tcb"],
            last_bjd_tcb=kept[-1]["bjd_tcb"],
            hashes=b.provenance([ip, ap]),
        ),
    )
    print(counts)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fetch", action="store_true", help="Fetch missing files into work/inputs")
    p.add_argument("--old", type=Path, help="Optional historical snapshot cross-check")
    p.add_argument("--manifest", action="store_true")
    opts = p.parse_args()
    if opts.fetch:
        fetch(FILES)
    if opts.manifest:
        manifest()
    audit()
    check_rvs(opts.old)
