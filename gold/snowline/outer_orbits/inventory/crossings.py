"""Check both sides of 10 Jupiter masses in CLS–Gaia II and Cui Table S1."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tarfile

import numpy as np
import pandas as pd
from five_model import INPUT, HERE, OUT, data
from posterior import write

URL = "https://arxiv.org/src/2612.06266"
DIGEST = "197f01ad03d3a6a8fc873f4cf9520bce3b9e004c2e0e2a3eb84e2b0edff513b3"
BASE = HERE.parents[1] / "selection"


def catalogue():
    return pd.read_table(BASE / "results/cui_orbits.tsv")


def extract(source, out, download=False):
    if download:
        subprocess.run(["curl", "-fL", URL, "-o", str(source)], check=True)
    with tarfile.open(source) as z:
        src = z.extractfile("main.tex").read()
    if sha256(src).hexdigest() != DIGEST:
        raise ValueError("Changed CLS-Gaia II source")
    text = src.decode().split(r"\tablecaption{Fitted Planet Parameters")[1]
    block = text.split(r"\startdata")[1].split(r"\enddata")[0]
    names = [s for s in block.splitlines() if re.match(r"(HD|GJ|HIP) \d+ [b-f]", s)]
    if len(names) != 33 or len({" ".join(s.split()[:2]) for s in names}) != 14:
        raise ValueError("Unexpected paper table")
    a = catalogue()
    rows = []
    for row in names:
        cat, num, letter = row.split()[:3]
        if cat == "GJ":
            continue
        b = a[a.hd.eq(int(num))] if cat == "HD" else a[a.hip_id.eq(int(num))]
        if not len(b):
            continue
        if len(b) != 1:
            raise ValueError("Check multiple matches")
        values = dict(host=b.iloc[0].host, component=letter)
        for key, cell in zip(["mj", "days", "au", "e"], row.split("&")[1:5]):
            v, sd = cell.strip(" $").split(r" \pm ")
            values[key] = float(v)
            values[key + "_sd"] = float(sd)
        rows.append(values)
    if len(rows) != 10 or len(set(r["host"] for r in rows)) != 5:
        raise ValueError("Changed overlaps")
    write(rows, "handley", out)


def describe(v, scenario):
    z = v[(v.mass >= 10.0) & (v.mass < 20.0)]
    i = z[(z.au >= 2.0) & (z.au < 5.0)]
    o = z[(z.au >= 5.0) & (z.au < 20.0)]
    return dict(
        scenario=scenario,
        inner=len(i),
        outer=len(o),
        inner_e=i.e.mean(),
        outer_e=o.e.mean(),
        contrast=i.e.mean() - o.e.mean(),
        inner_hosts=",".join(sorted(i.host)),
        outer_hosts=",".join(sorted(o.host)),
    )


def matched(q):
    a = catalogue()
    stars = pd.read_table(BASE / "inputs/legacy/stars.tsv", dtype={"name": "str"}).set_index("name")
    matches = []
    for host, g in q.groupby("host"):
        r = a[a.host == host].iloc[0]
        if not np.isclose(r.days, 365.25 * r.years, atol=0.0001):
            raise ValueError("Cui period column")
        j = abs(g.days / r.days - 1.0).idxmin()
        best = g.loc[j]
        star = stars.loc[str(int(r.hd))]
        match = abs(best.days / r.days - 1.0)
        if match > 0.2:
            raise ValueError("Unclear period agreement")
        matches.append(
            dict(
                host=host,
                orbit=r.orbit,
                days=r.days,
                old_mj=r.mass,
                old_au=r.au,
                old_e=r.e,
                component=best.component,
                new_days=best.days,
                difference=match,
                new_mj=best.mj,
                error_mj=best.mj_sd,
                new_au=best.au,
                new_e=best.e,
                stellar_mass=star.mass_c,
                stellar_error=star.mass_err_c,
                logg=star.logg_c,
                stellar_cut=(0.6 <= star.mass_c <= 1.4 and star.logg_c > 3.9),
            )
        )
    return matches


def run(out, table=None):
    q = data("handley") if table is None else pd.read_table(table)
    a = catalogue()
    matches = matched(q)
    write(matches, "handley_matches", out)
    rows = [describe(a, "published")]
    for label in ["migrate_only", "all_five", "refresh_hosts", "only_183263", "only_169830"]:
        b = a.copy()
        for m in matches:
            if label.startswith("only_") and m["host"] != "HD" + label[5:]:
                continue
            mask = b.orbit == m["orbit"]
            if mask.sum() != 1:
                raise ValueError("Ambiguous reference")
            if label == "refresh_hosts" and not m["stellar_cut"]:
                b = b.loc[~mask].copy()
                continue
            b.loc[mask, "mass"] = m["new_mj"]
            if label != "migrate_only":
                b.loc[mask, "au"] = m["new_au"]
                b.loc[mask, "e"] = m["new_e"]
        rows.append(describe(b, label))
    write(rows, "handley_contrast", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.source:
        extract(a.source, a.out or INPUT, a.download)
    else:
        run(a.out or OUT)
