"""Prepare two possible entrants from the five period matches with Handley et al."""
import argparse
from io import BytesIO
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from prepare_orbits import prepare_astrometry, save
from download_dr4 import META, ESA, epochs
from legacy_inputs import select

PAIRS = {169830: (90485, 4048037707717866880), 183263: (95740, 4296208099222829568)}


def run(t, hip, out, download):
    f = BASE.parents[1] / "selection"
    entries = pd.read_table(f / "results/cui_orbits.tsv")
    from crossings import matched

    h = pd.DataFrame(matched(pd.read_table(out / "handley.tsv")))
    selected = h[(h.old_mj < 10.0) & (h.new_mj >= 10.0) & (h.new_mj < 20.0)]
    a = entries[entries.orbit.isin(selected.orbit)]
    actual = {int(u.hd): (int(u.hip_id), int(u.source_id)) for u in a.itertuples()}
    if actual != PAIRS:
        raise ValueError("Changed HD to HIP/DR4 correspondence")
    directory = t / "new2"
    if download:
        directory.mkdir(exist_ok=True, parents=True)
        ids = [i[1] for i in PAIRS.values()]
        sql = (
            "SELECT "
            + META
            + " FROM gaiadr4.gaia_source WHERE source_id IN ("
            + ",".join(map(str, ids))
            + ")"
        )
        subprocess.run(
            [
                "curl",
                "-fL",
                "--retry",
                "2",
                "-G",
                ESA,
                "--data-urlencode",
                "LANG=ADQL",
                "--data-urlencode",
                "REQUEST=doQuery",
                "--data-urlencode",
                "FORMAT=csv",
                "--data-urlencode",
                "QUERY=" + sql,
                "-o",
                str(t / "entrants.csv"),
            ],
            check=True,
        )
        epochs(ids, directory / "delivery.vot")
    s, scans, gaia = prepare_astrometry(
        directory, t / "entrants.csv", t / "hgca_github.fits", hip, PAIRS
    )
    data = {k: v for k, v in select(t / "cls_paper.tar.gz") if k.startswith("legacy_tables/")}
    r = pd.read_csv(
        BytesIO(data["legacy_tables/legacy_data.csv"]),
        dtype={"name": "str"},
        float_precision="round_trip",
    )
    r = r[r.name.isin(map(str, PAIRS))].copy()
    r["hd"] = r.name.astype(int)
    r = r.rename(columns={"mnvel": "rv", "errvel": "sigma"})
    r["source"] = "CLS"
    r = r["hd tel jd rv sigma source".split()].sort_values(["hd", "jd", "tel"])
    v = pd.read_csv(
        BytesIO(data["legacy_tables/planet_list.csv"]),
        dtype={"hostname": "str"},
        float_precision="round_trip",
    )
    v = v[v.hostname.isin(map(str, PAIRS))].copy()
    v["hd"] = v.hostname.astype(int)
    v = v["hd status pl_index per tc w k e".split()].sort_values(["hd", "pl_index"])
    if len(v) != 4 or not v.status.eq("K").all():
        raise ValueError("Check CLS planets")
    stars = pd.read_table(f / "inputs/legacy/stars.tsv", dtype={"name": "str"})
    stars = stars[stars.name.isin(map(str, PAIRS))].copy()
    stars["hd"] = stars.name.astype(int)
    s = s.join(stars.set_index("hd")[["mass_c", "mass_err_c", "logg_c", "visits"]], on="hd")
    if (
        len(r) != 442
        or not r.sigma.gt(0.0).all()
        or not np.array_equal(r.groupby("hd").size(), s.visits)
    ):
        raise ValueError("Check complete velocity time series")
    # CLSI repeats seven observations with identical time, value and uncertainty.
    twins = r.duplicated()
    removed = r[twins].copy()
    if len(removed) != 7 or not (removed.hd.eq(183263) & removed.tel.eq("apf")).all():
        raise ValueError("Check APF repeat rows")
    r = r[~twins].copy()
    s["unique_rv"] = s.hd.map(r.groupby("hd").size())
    if r.duplicated(["hd", "jd", "tel"]).any():
        raise ValueError("Check duplicates")
    print(s[["hd", "gaia", "hip_scans", "mass_c", "mass_err_c", "visits"]].to_string())
    out.mkdir(exist_ok=True, parents=True)
    for q, key in [
        (s.reset_index(), "stars"),
        (pd.concat(scans), "hip"),
        (pd.concat(gaia), "gaia"),
        (r, "velocities"),
        (removed, "duplicates"),
        (v, "starts"),
    ]:
        save(q, out, "entry_" + key)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=BASE / "inputs")
    p.add_argument("--t", type=Path, required=True)
    p.add_argument("--hip", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    run(**vars(p.parse_args()))
