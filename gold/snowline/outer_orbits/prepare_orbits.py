"""Rebuild the three follow-up data sets from public archives, keeping all velocity visits."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"
sys.path.insert(0, str(HERE.parent / "selection"))
from dr4_epochs import EPOCH_KEYS, EPOCH_NAMES, convert, read_votable
from baseline_inputs import hip_schedule, reference_points, HGCA_HASH, velocity_position, unit, RAD
from legacy_inputs import select
from frames import require

IDS = {
    26161: (19428, 169149766470219520),
    33636: (24205, 3238810137558836352),
    68988: (40687, 1090159839002347136),
}


def save(q, out, key):
    q.to_csv(out / (key + ".tsv"), sep="\t", index=False, na_rep="")


def prepare_astrometry(archive, metadata, hgca, hip, pairs):
    from astropy.io import fits
    import gaiamock as gm
    import gaiamock.dr4 as dr

    require(gm.__version__ == "1.1.0", "Check OpenOrbit version")
    require(sha256(hgca.read_bytes()).hexdigest() == HGCA_HASH, "Changed HGCA")
    d = fits.getdata(hgca, 1)
    sub = d[np.isin(d["hip_id"], [i[0] for i in pairs.values()])]
    h = pd.DataFrame(
        {
            key: np.asarray(sub[key], dtype=np.int64 if key.endswith("id") else float)
            for key in d.dtype.names
            if key != "radial_velocity_source"
        }
    ).set_index("gaia_source_id")
    x = (
        pd.read_csv(metadata, float_precision="round_trip", index_col="source_id")
        .drop(
            columns=[
                "pmra",
                "pmdec",
                "parallax",
                "parallax_error",
                "radial_velocity_error",
                "ruwe",
                "rv_used_in_astrometry",
                "ipd_frac_multi_peak",
                "ipd_frac_odd_win",
                "ipd_gof_harmonic_amplitude",
                "visibility_periods_used",
            ]
        )
        .rename(columns={"radial_velocity": "rv_dr4"})
    )
    ids = set(i[1] for i in pairs.values())
    a = read_votable(archive / "delivery.vot")
    require(
        ids == set(x.index) == set(h.index) == set(a) and h.index.is_unique and x.index.is_unique,
        "Wrong IDs",
    )
    h = h.join(x).join(reference_points(archive.parent, archive.name, ids))
    h["offset_arcsec"] = RAD * np.linalg.norm(unit(h.ra, h.dec) - velocity_position(h), axis=1)
    require(h.offset_arcsec.max() < 1.0, "Ambiguous crossmatch")
    h["hd"] = [next(k for k, w in pairs.items() if w[1] == sid) for sid in h.index]
    h = h.sort_values("hd")
    scans, info, gaia = [], [], []
    for sid, g in h.iterrows():
        k = int(g.hd)
        require(pairs[k] == (int(g.hip_id), sid), "Wrong HIP")
        q, m = hip_schedule(int(g.hip_id), hip)
        scans.append(q)
        series = dr.reduce_epoch_astrometry(
            map(convert, a[sid]), gate4=g.phot_g_mean_mag < dr.GATE4_G_MAX
        )
        v = pd.DataFrame({name: series[key] for name, key in zip(EPOCH_NAMES, EPOCH_KEYS)})
        v["template"] = dr.field_template(v.t.to_numpy(), v.transit_id.to_numpy(), g.bp_rp)
        v["perspective"] = dr.perspective_correction(
            v.t, v.psi, v.pf, g.parallax_gaia, g.pmra_hg, g.pmdec_hg, g.rv_dr4
        )
        v.insert(0, "hd", k)
        m.update(raw=len(a[sid]), gaia=len(v), clipped_ccds=series["n_clipped_ccds"])
        info.append(m)
        gaia.append(v)
        print(
            k,
            m,
            series["reasons"],
            "span_d",
            np.ptp(v.t.values) * 365.25,
            "formal error",
            np.percentile(v.error, [0, 50, 100]),
            "max perspective",
            abs(v.perspective).max(),
        )
        require(
            len(v) > 35 and v.error.gt(0).all() and v.transit_id.is_unique, "Unexpected transits"
        )
    h = h.join(pd.DataFrame(info).set_index("hip_id"), on="hip_id")
    return h, scans, gaia


def prepare(archive, metadata, hgca, hip, cls, out):
    h, scans, gaia = prepare_astrometry(archive, metadata, hgca, hip, IDS)
    data = {k: v for k, v in select(cls) if k.startswith("legacy_tables/")}
    rv = pd.read_csv(
        BytesIO(data["legacy_tables/legacy_data.csv"]),
        dtype={"name": "str"},
        float_precision="round_trip",
    )
    rv = rv[rv.name.isin(map(str, IDS))].copy()
    rv["hd"] = rv.name.astype(int)
    rv = rv[["hd", "jd", "mnvel", "errvel", "sval", "tel"]].sort_values(["hd", "jd"], kind="stable")
    w = pd.read_csv(
        BytesIO(data["legacy_tables/planet_list.csv"]),
        dtype={"hostname": "str"},
        float_precision="round_trip",
    )
    w = w[w.hostname.isin(map(str, IDS))].copy()
    w = w.rename(columns={"hostname": "hd"})
    st = pd.read_table(HERE.parent / "selection/inputs/legacy/stars.tsv", dtype={"name": str})
    st = st[st.name.isin(map(str, IDS))].copy()
    st["hd"] = st.name.astype(int)
    h = h.join(st.set_index("hd")[["mass_c", "mass_err_c", "visits"]], on="hd")
    require(
        rv.errvel.gt(0).all()
        and len(w) == 5
        and (h.visits.values == rv.groupby("hd").size().values).all(),
        "Check visit totals",
    )
    print(
        rv.groupby(["hd", "tel"]).agg(
            {"jd": ["size", "min", "max"], "errvel": "median", "sval": ["count", "min", "max"]}
        )
    )
    out.mkdir(parents=True, exist_ok=True)
    save(h.reset_index(), out, "stars")
    save(pd.concat(scans), out, "hip")
    save(pd.concat(gaia), out, "gaia")
    save(rv, out, "rv")
    save(w["hd status pl_index per tc w k e".split()], out, "starts")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("archive", "metadata", "hgca", "hip", "cls"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--out", type=Path, default=INPUT)
    prepare(**vars(p.parse_args()))
