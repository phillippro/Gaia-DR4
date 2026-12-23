"""Prepare inputs for RV inference from downloaded tables."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers


def lam():
    for f in sorted(Path("ground").glob("*.tsv")):
        name = ""
        for l in f.read_text().splitlines():
            if l.startswith("#Name: "):
                name = l[7:]
            if l.startswith("_r\t"):
                cols = l.split("\t")
            if (
                name not in ("V/162/dr11m", "V/162/dr11sl")
                or not l
                or not l[0].isdigit()
            ):
                continue
            r = {k: v.strip() for k, v in zip(cols, l.split("\t"))}
            if name.endswith("m") and r["coadd"] != "1":
                continue
            yield dict(source_id=f.stem, table=name, **r)


iers.conf.auto_download = False
d = pd.read_csv("rv_hosts.csv", dtype={"source_id": "int64", "region": str})
d.index = d.source_id
for label in ["ground", "south"]:
    assert {int(f.stem) for f in Path(label).glob("*.tsv")} == set(d.index)
assert {i.stem for i in Path("raw").glob("*.csv")} == set(d.region)
assert len(list(Path("ground").glob("apogee*.csv"))) == 4

cols = ["source_id", "tcb_jd", "rv_kms", "err_kms", "instrument"]
a = pd.concat(
    [pd.read_csv(i) for i in sorted(Path("raw").glob("*.csv"))], ignore_index=True
)
assert set(a.source_id) == set(d.index)
bad = a.outlier_status.isin([1, 4, 5, 6, 9, 11, 13, 15])
ok = (
    a.rv_validity_flag
    & ~a.rv_assumed_sb2
    & ~a.emission_lines
    & np.isfinite(a.obs_time_rv + a.radial_velocity + a.radial_velocity_error)
    & (a.radial_velocity_error > 0)
)
a["used"] = ok & ~bad
a["tcb_jd"] = a.obs_time_rv + 2455197.5
a["instrument"] = "GaiaRVS"
a["rv_kms"] = a.radial_velocity
a["err_kms"] = a.radial_velocity_error
a.sort_values(["source_id", "tcb_jd"]).to_csv("rv_rvs_audit.csv", index=False)
print(len(a), sum(ok), sum(a.used), a[a.used].source_id.nunique(), flush=True)
results = a.loc[a.used, cols].to_dict("records")
ground = []


def add(sid, jd, rv, err, inst, flag, name, sep):
    pos = d.loc[sid]
    sky = SkyCoord(pos.ra, pos.dec, unit=u.deg)
    t = Time(
        float(jd),
        format="jd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m),
    )
    bjd = (t.tdb + t.light_travel_time(sky)).tcb.jd
    v = dict(zip(cols, [sid, bjd, float(rv), float(err), inst]))
    results.append(v)
    ground.append(dict(**v, catalogue_jd=jd, flag=flag, visit=name, sep_arcsec=sep))


for f in sorted(Path("ground").glob("apogee*.csv")):
    b = pd.read_csv(f, skiprows=1)
    if b.empty:
        continue
    j, s, _ = SkyCoord(b.ra, b.dec, unit=u.deg).match_to_catalog_sky(
        SkyCoord(d.ra, d.dec, unit=u.deg)
    )
    for r, p, sep in zip(b.itertuples(), j, s.arcsec):
        if (
            sep < 1
            and r.vrelerr > 0
            and abs(r.vhelio) < 1000
            and r.snr > 10
            and r.starflag in [0, 512, 1024]
        ):
            add(
                d.index[p],
                r.jd,
                r.vhelio,
                r.vrelerr,
                "APOGEE",
                r.starflag,
                r.visit_id,
                sep,
            )
# DR20 reproduces the DR17 APOGEE visits. Match both ID and MJD and count once.
extra = pd.read_csv("sdss20_apogee.csv", skiprows=1)
assert set(extra.release) == {"dr17"}
assert len(extra) == len(ground) == 13
for hit in ground:
    compatible = extra[
        (extra.gaia_dr3_source_id == hit["source_id"])
        & (abs(extra.v_rad - hit["rv_kms"]) < 0.0001)
    ]
    assert len(compatible) and any(
        abs(compatible.mjd + 2400000.5 - hit["catalogue_jd"]) < 1.5
    )
l = pd.DataFrame(lam()).drop_duplicates(["source_id", "table", "ObsID"])
for r in pd.read_csv("sdss20_boss.csv", skiprows=1).itertuples():
    sid = r.gaia_dr3_source_id
    if sid not in d.index:
        continue
    sep = (
        SkyCoord(r.ra, r.dec, unit=u.deg)
        .separation(SkyCoord(d.loc[sid].ra, d.loc[sid].dec, unit=u.deg))
        .arcsec
    )
    if (
        sep < 1
        and r.zwarning_flags == 0
        and r.snr > 10
        and r.xcsao_e_v_rad > 0
        and r.xcsao_rxc > 6
    ):
        t = Time((r.tai_beg + r.tai_end) / 172800.0, format="mjd", scale="tai")
        assert abs(t.utc.mjd - r.mjd) < 1.5
        add(
            sid,
            t.utc.jd,
            r.xcsao_v_rad,
            r.xcsao_e_v_rad,
            "BOSS",
            r.zwarning_flags,
            r.spectrum_pk,
            sep,
        )
for _, r in l.iterrows():
    if float(r["_r"]) > 1 or str(r.GaiaDR3) != r.source_id:
        continue
    m = r.table.endswith("m")
    if m and r.fRVbr != "0":
        continue
    rv, err = (r.RVbr1, r.e_RVbr1) if m else (r.RV, r.e_RV)
    if not rv or not err or float(err) <= 0:
        continue
    add(
        int(r.source_id),
        int(r.MJD) + 2400001.0,
        rv,
        err,
        "LAMOST_MRS" if m else "LAMOST_LRS",
        r.fRVbr if m else "",
        r.ObsID,
        r["_r"],
    )
pd.DataFrame(ground).sort_values(["source_id", "tcb_jd"]).to_csv(
    "rv_ground_audit.csv", index=False
)
out = pd.DataFrame(results).sort_values(["source_id", "tcb_jd"])
assert not out[cols].isna().any().any()
assert not out.duplicated(["source_id", "tcb_jd", "instrument"]).any()
print(out.groupby("instrument").agg({"source_id": ["size", "nunique"]}))
print("total", len(out), out.source_id.nunique())
out.to_csv("rv_epochs.csv", index=False)


def parse():
    for path in sorted(Path("south").glob("*.tsv")):
        lines = path.read_text().splitlines()
        for line in lines:
            if line.startswith("#Name: "):
                name = line[7:]
            if line.startswith("_r\t"):
                cols = line.split("\t")
            if line and line[0].isdigit():
                x = {k: v.strip() for k, v in zip(cols, line.split("\t"))}
                if name == "J/MNRAS/506/150/spect":
                    print(
                        "GALAH survey, excluded pending quality validation",
                        path.stem,
                        x.get("Flagsp"),
                        x.get("RVgalah"),
                        x.get("e_RVgalah"),
                    )
                elif name == "III/283/ravedr6":
                    if (
                        float(x["_r"]) < 1
                        and float(x["e_HRV"]) > 0
                        and float(x["R"]) > 20
                        and float(x["S/N"]) > 20
                    ):
                        yield dict(source_id=int(path.stem), **x)


if __name__ == "__main__":
    tab = pd.DataFrame(parse())
    pos = SkyCoord(tab.RAJ2000.astype(float), tab.DEJ2000.astype(float), unit=u.deg)
    day = tab["Obs.date"] + "T"
    begin = Time((day + tab["Obs.st"]).to_list(), scale="utc")
    end = Time((day + tab["Obs.end"]).to_list(), scale="utc")
    delta = end.jd - begin.jd
    mid = Time(
        begin.jd + (delta + (delta < 0)) / 2,
        format="jd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m),
    )
    tab["tcb_jd"] = (mid.tdb + mid.light_travel_time(pos)).tcb.jd
    tab["instrument"] = "RAVE"
    tab["rv_kms"] = tab.HRV.astype(float)
    tab["err_kms"] = tab.e_HRV.astype(float)
    tab = tab.sort_values(["source_id", "tcb_jd"])
    cols = ["source_id", "tcb_jd", "rv_kms", "err_kms", "instrument"]
    print(tab[cols].to_string(index=False))
    tab[cols].to_csv("rv_rave.csv", index=False)
    tab[
        cols + ["_r", "ObsID", "R", "cHRV", "S/N", "Obs.date", "Obs.st", "Obs.end"]
    ].to_csv("rv_rave_audit.csv", index=False)

assert len(a) == 1482 and sum(ok) == 678 and a.used.sum() == 667
assert len(out) == 698 and len(tab) == 6
all_rows = pd.concat([out, tab[cols]], ignore_index=True)
assert len(all_rows) == 704 and all_rows.source_id.nunique() == 23
assert not all_rows.duplicated(["source_id", "tcb_jd", "instrument"]).any()
provenance = pd.read_csv("rvs_all.csv").set_index("source_id")
assert set(provenance.index) == set(d.index)
assert (
    not provenance.rv_assumed_sb2.any()
    and not (provenance.fraction_double_lined > 0).any()
)
quality = d[["source_id", "region", "radial_velocity", "radial_velocity_error"]].copy()
quality["rvs_rows"] = a.groupby("source_id").size()
quality["rvs_valid"] = a.groupby("source_id").rv_validity_flag.sum()
quality["rvs_outlier_excluded"] = (
    a[ok & bad].groupby("source_id").size().reindex(d.index, fill_value=0)
)
for name, group in all_rows.groupby("instrument"):
    quality[name] = group.groupby("source_id").size().reindex(d.index, fill_value=0)
quality["n_epochs"] = (
    all_rows.groupby("source_id").size().reindex(d.index, fill_value=0)
)
quality["span_days"] = all_rows.groupby("source_id").tcb_jd.agg(
    lambda t: t.max() - t.min()
)
quality["fraction_double_lined"] = provenance.fraction_double_lined
quality["rvs_scan_signal_sig"] = provenance.scan_angle_signal_significance
quality.to_csv("rv_coverage.csv", index=False)
print("Verified", len(all_rows), "rows.")
