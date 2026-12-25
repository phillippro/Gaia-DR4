"""Verify and reduce the publicly archived California Legacy Survey I data."""
import argparse
from hashlib import sha1
import io
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd

from audit import INPUT, require, write

COMMIT = "689d49178f8cab5a0c8d5291035786423c530953"
URL = "https://codeload.github.com/leerosenthalj/CLSI/tar.gz/" + COMMIT
BASE = INPUT / "legacy"
EARTHS = 317.8284065946748
TABLES = "legacy_tables/"
PFX = "completeness/recoveries_all/"
SUFFIX = "_recoveries.csv"


def read(data, name, *fields):
    return pd.read_csv(
        io.BytesIO(data), dtype={name: "str"}, usecols=[name, *fields], float_precision="round_trip"
    )


def select(path):
    pins = pd.read_table(BASE / "sources.tsv").set_index("path")
    require(len(pins) == 722 and pins.index.is_unique, "Incomplete CLS inventory")
    seen = set()
    with tarfile.open(path, "r|*") as t:
        for it in t:
            root, _, key = it.name.partition("/")
            if key not in pins.index:
                continue
            tag = pins.loc[key]
            require(
                root == "CLSI-" + COMMIT
                and key not in seen
                and it.isfile()
                and it.size == tag["size"],
                "Check CLS member " + key,
            )
            data = t.extractfile(it).read()
            require(
                sha1(b"blob " + str(len(data)).encode() + bytes(1) + data).hexdigest() == tag.sha1,
                "Changed CLS data " + key,
            )
            seen.add(key)
            yield key, data
    require(len(seen) == 722, "Missing CLS files")


def prepare(path, out):
    summary, records = [], []
    for name, b in select(path):
        if name.startswith(PFX):
            tag = name[len(PFX) : -len(SUFFIX)]
            d = pd.read_csv(
                io.BytesIO(b),
                float_precision="round_trip",
                usecols=[
                    "Unnamed: 0",
                    "inj_period",
                    "inj_e",
                    "inj_msini",
                    "inj_au",
                    "rec_period",
                    "rec_msini",
                    "rec_au",
                    "recovered",
                ],
            )
            idx = d["Unnamed: 0"]
            require(
                len(d) == 1000 and d.recovered.dtype == bool and idx.notna().all(),
                "Unexpected CLS injection format for " + tag,
            )
            ok = np.isfinite(d.inj_msini) & np.isfinite(d.inj_period) & np.isfinite(d.inj_au)
            require(ok.all() and d.inj_msini.min() > 0 and d.inj_au.min() > 0, "Invalid injection")
            d["inj_mj"] = d.inj_msini / EARTHS
            d["fit_mj"] = d.rec_msini.where(d.recovered) / EARTHS
            d.rename(columns={"Unnamed: 0": "trial"}, inplace=True)
            d["name"] = tag
            z = d.loc[d.inj_mj.ge(5.0) & d.inj_mj.lt(20.0)].drop(columns=["inj_msini", "rec_msini"])
            summary.append(
                dict(
                    name=tag,
                    archive_n=len(d),
                    unique_indices=idx.nunique(),
                    minimum_index=idx.min(),
                    maximum_index=idx.max(),
                    period_min=d.inj_period.min(),
                    period_max=d.inj_period.max(),
                    all_recovered=d.recovered.sum(),
                    retained=len(z),
                )
            )
            records.append(z)
            if len(records) % 180 == 0:
                print(len(records), "injection files verified", flush=True)
        elif name == TABLES + "stellar_parameters.csv":
            h = read(b, "name", "mass_c", "mass_err_c", "logg_c", "parallax")
        elif name == TABLES + "legacy_data.csv":
            r = read(b, "name", "jd")
        elif name == TABLES + "planet_list.csv":
            fields = [
                x + "_" + kind
                for x in ("mass", "per", "axis", "e")
                for kind in ("med", "minus", "plus")
            ]
            p = read(b, "hostname", "status", "pl_index", *fields)
        else:
            raise ValueError(name)
    a = pd.DataFrame(summary)
    x = pd.concat(records, ignore_index=True)
    require(
        len(a) == a.name.nunique() == len(h) == 719 and set(a.name) == set(h.name),
        "Unmatched synthetic star",
    )
    require(len(r) == 104720 and len(p) == 330, "Changed survey")
    require(
        set(r.name) - set(h.name) == {"168723"} and set(h.name) - set(r.name) == {"gl406"},
        "Check names in the stellar and RV lists",
    )
    visits = r.groupby("name").jd.agg(["size", "min", "max"]).reset_index()
    visits.columns = ["name", "visits", "first_jd", "last_jd"]
    h = h.merge(a, on="name", validate="one_to_one").merge(
        visits, on="name", how="left", validate="one_to_one"
    )
    h["span_yr"] = (h.last_jd - h.first_jd) / 365.25
    h["in_range"] = h.mass_c.between(0.6, 1.4)
    h["dwarf"] = h.in_range & h.logg_c.gt(3.9)
    require(h[h.in_range].span_yr.gt(0).all(), "No RV data for eligible host")
    out.mkdir(exist_ok=True, parents=True)
    write(h, "stars", out)
    write(p, "signals", out)
    x.sort_values(["name", "trial"]).to_parquet(out / "injections.parquet", index=False)
    print(
        "Parents",
        len(h),
        h.in_range.sum(),
        h.dwarf.sum(),
        "trials",
        a.archive_n.sum(),
        len(x),
        "unique",
        a.unique_indices.sum(),
        "recovered",
        x.recovered.sum(),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--out", type=Path, default=BASE)
    a = p.parse_args()
    prepare(a.source, a.out)
