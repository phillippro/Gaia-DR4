"""Rebuild data for the five 10–20 Jupiter-mass wide entries in Cui et al."""
import argparse
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from hashlib import sha256

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from prepare_orbits import prepare_astrometry, save
from hires import URL
from frames import require
from download_dr4 import epochs

HARPS = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/636/A74/rvbank&-out.all&-out.max=1000&Name=HD"
CONE = "SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,radial_velocity FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',1.5841647445855993,-49.07538507225021,0.0033))"
META = "SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,tentative_parallax_bias,pmra,pmdec,radial_velocity,radial_velocity_error,rv_used_in_astrometry,ruwe,ipd_frac_multi_peak,ipd_frac_odd_win,ipd_gof_harmonic_amplitude,visibility_periods_used FROM gaiadr4.gaia_source WHERE source_id IN (3073443760538892032,5214209564293214208,4976894960284258048,1631084478574318976,6828450688663428224)"
SOURCES = {
    "vout2": URL + "72659",
    "vout3": URL + "156279",
    "vb142": HARPS + "142A",
    "vb1": HARPS + "62364",
    "vb2": HARPS + "72659",
    "vb3": HARPS + "204313",
    "aaps2": "https://arxiv.org/src/1205.2765",
    "other50": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/585/A134/hd204313&-out.all&-out.max=500",
    "fengplanets.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/262/21/table3&-out.all&-out.max=500",
}


def fetch(raw, pairs):
    for key, url in SOURCES.items():
        subprocess.run(["curl", "-fL", "--retry", "2", url, "-o", str(raw / key)], check=True)
    for name, sql in [("c5meta.csv", META), ("hd142cone.csv", CONE)]:
        subprocess.run(
            [
                "curl",
                "-fL",
                "--retry",
                "2",
                "-G",
                "https://gea.esac.esa.int/tap-server/tap/sync",
                "--data-urlencode",
                "LANG=ADQL",
                "--data-urlencode",
                "REQUEST=doQuery",
                "--data-urlencode",
                "FORMAT=csv",
                "--data-urlencode",
                "QUERY=" + sql,
                "-o",
                str(raw / name),
            ],
            check=True,
        )
    epochs([i[1] for i in pairs.values()], raw / "cui5dr/delivery.vot")


def table(t, key):
    return pd.read_table(t / key, comment="#", dtype=str).iloc[2:]


def velocities(t):
    segments = []

    def add(k, inst, d, v, e, src):
        y = pd.DataFrame(
            dict(
                hd=k,
                tel=inst,
                jd=np.asarray(d, float),
                rv=np.asarray(v, float),
                sigma=np.asarray(e, float),
                source=src,
            )
        )
        if (
            y.isna().any().any()
            or not y.sigma.gt(0).all()
            or y.jd.min() < 2449900.0
            or y.jd.max() > 2460000.0
        ):
            raise ValueError("Check time and velocity columns " + src)
        segments.append(y)

    with tarfile.open(t / "aaps2") as z:
        a = z.extractfile("ms.tex").read()
        require(
            sha256(a).hexdigest()
            == "1c7aa6f827e73788234a7c846a89af6e4d9e7d28e171d2087d0743cba159aa79",
            "AAT source changed",
        )
        tab = a.decode("latin1").split(r"\label{142vels}")[1].split(r"\enddata")[0]
        u = np.array(re.findall(r"([0-9.]+)\s*&\s*([-0-9.]+)\s*&\s*([0-9.]+)", tab), dtype=float)
        add(142, "aat", u[:, 0] + 2400000.0, u[:, 1], u[:, 2], "aaps2")
    for k, key in [(142, "vb142"), (62364, "vb1"), (72659, "vb2"), (204313, "vb3")]:
        a = table(t, key)
        require(
            set(a.Name.str.strip()) == {"HD" + str(k) + ("A" if k == 142 else "")},
            "Check HARPS identifiers",
        )
        d = a.BJD.astype(float)
        require(not d.between(2457162.0, 2457176.0).any(), "HARPS upgrade date")
        a = a[a.Flag.astype(int) == 0]
        add(
            k,
            np.where(a.BJD.astype(float) < 2457170.0, "harps_pre", "harps_post"),
            a.BJD,
            a.DRVmlcnzp,
            a.e_DRVmlcnzp,
            key,
        )
    for k, key in [(72659, "vout2"), (156279, "vout3")]:
        a = table(t, key)
        require(set(a.Name.str.strip()) == {"HD" + str(k)}, "Check HIRES names")
        require(not a.BJD.astype(float).between(2453200.0, 2453237.0).any(), "HIRES upgrade date")
        add(
            k,
            np.where(a.BJD.astype(float) < 2453230.0, "hires_pre", "hires_post"),
            a.BJD,
            a.RVcor,
            a.e_RVcor,
            key,
        )
    a = table(t, "other50")
    b = a[a.Instr.str.strip() == "HARPS"]
    match = segments[[int(q.hd.iloc[0]) for q in segments].index(204313)]
    nearest = np.min(
        abs((b.BJD.astype(float).to_numpy()[:, None] + 2400000.0) - match.jd.to_numpy()), axis=1
    )
    require(len(b) == 93 and np.median(nearest) < 0.02, "Check Díaz BJD origin")
    for name in ("CORALIE98", "CORALIE07"):
        y = a[a.Instr.str.strip() == name]
        add(
            204313,
            name,
            y.BJD.astype(float) + 2400000.0,
            y.RV.astype(float) * 1000.0,
            y.e_RV.astype(float) * 1000.0,
            "other50",
        )
    q = pd.concat(segments, ignore_index=True).sort_values(["hd", "jd", "tel"])
    require(not q.duplicated(["hd", "tel", "jd"]).any(), "Duplicate velocity")
    print(
        q.groupby(["hd", "tel"]).agg({"jd": ["size", "min", "max"], "sigma": "median", "rv": "std"})
    )
    return q


def import_five(t, hgca, hip, out, download):
    c = pd.read_table(BASE.parents[1] / "selection/results/cui_orbits.tsv")
    b = c[(c.mass >= 10.0) & (c.mass < 20.0) & (c.au >= 5.0) & (c.au < 20.0)]
    pairs = {int(r.hd): (r.hip_id, r.source_id) for r in b.itertuples()}
    require(set(pairs) == {142, 62364, 72659, 156279, 204313}, "Changed inventory")
    if download:
        (t / "cui5dr").mkdir(exist_ok=True, parents=True)
        fetch(t, pairs)
    h, scans, gaia = prepare_astrometry(t / "cui5dr", t / "c5meta.csv", hgca, hip, pairs)
    q = velocities(t)
    out.mkdir(exist_ok=True, parents=True)
    save(h.reset_index(), out, "stars")
    save(pd.concat(scans), out, "hip")
    save(pd.concat(gaia), out, "gaia")
    save(q, out, "velocities")
    cone = pd.read_csv(t / "hd142cone.csv", float_precision="round_trip")
    require(len(cone) == 2 and abs(cone.parallax.diff().iloc[-1]) < 0.1, "Check companion")
    save(cone.sort_values("source_id"), out, "binary")
    a = table(t, "fengplanets.tsv")
    z = a[a.Host.str.strip().isin("HD " + str(hd) for hd in pairs.keys())].copy()
    require(len(z) == 12, "Reference fits changed")
    z["hd"] = z.Host.str.split().str[1].astype(int)
    v = z[["hd", "Companion", "Per-d", "e", "omega*", "Tp", "K", "i", "Omega"]].copy()
    v.columns = ["hd", "companion", "days", "e", "omega", "tp", "K", "i", "node"]
    for col in v.columns[1:]:
        v[col] = v[col].str.strip()
    save(v.sort_values("hd", kind="stable"), out, "literature")
    save(pd.DataFrame(SOURCES.items(), columns=["key", "url"]), out, "sources")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("t", "hgca", "hip"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--out", type=Path, default=BASE / "inputs")
    p.add_argument("--download", action="store_true")
    import_five(**vars(p.parse_args()))
