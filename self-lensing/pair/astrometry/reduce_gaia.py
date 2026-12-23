"""Reduce DR4 AF and RVS. Run fetch_gaia.py before this script."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from fetch_gaia import IDS


def flatten(table, keep=None):
    return pd.DataFrame(
        {
            k: np.asarray(table[k]).astype(np.asarray(table[k]).dtype.newbyteorder("="))
            for k in table.names
            if (keep is None or k in keep) and np.ndim(table[k]) == 1
        }
    )


def timing(d, t):
    d["bjd_tcb"] = t + 2455197.5
    d["dt_tcb"] = t - 2739.375
    d["btjd_tdb"] = Time(d.bjd_tcb, format="jd", scale="tcb").tdb.jd - 2457000
    return d


def rv(root, sid):
    d = fits.getdata(root / "rv.fits")
    assert (d["source_id"] == sid).all()
    t = flatten(d)
    t["use"] = (
        t.rv_validity_flag
        & np.isfinite(t.radial_velocity)
        & (t.radial_velocity_error > 0)
        & np.isfinite(t.radial_velocity_error)
        & np.isfinite(t.obs_time_rv)
    )
    timing(t, t.obs_time_rv)
    t.sort_values("bjd_tcb", inplace=True)
    t.to_csv(root / "rv.csv", index=False)
    print(
        "RV count, valid, possible double", len(t), t.use.sum(), t.rv_assumed_sb2.sum()
    )
    print(
        t.loc[
            ~t.use,
            [
                "transit_id",
                "bjd_tcb",
                "radial_velocity",
                "radial_velocity_error",
                "rv_invalid_reason",
            ],
        ]
    )


def ast(root, sid):
    d = fits.getdata(root / "ast.fits")
    assert (d["source_id"] == sid).all()
    fs = flatten(
        d,
        [
            "source_id",
            "transit_id",
            "ra0",
            "dec0",
            "agis_source_excess_noise",
            "obs_time_bary_corr",
            "parallax_factor_al",
            "transit_proc_flags",
            "transit_acq_flags",
            "multipeak",
            "blended",
            "g_mag",
        ],
    )
    a = fs.loc[fs.index.repeat(10)].reset_index(drop=True)
    a["ccd"] = np.tile(np.arange(10), len(d))
    for k in [
        "obs_time_tcb",
        "scan_pos_angle",
        "centroid_pos_al",
        "centroid_pos_error_al",
        "used_by_agis_al",
        "ccd_proc_flags",
        "colour_factor_al",
        "ipd_error_al",
        "gates",
    ]:
        a[k] = np.concatenate(d[k]).astype(np.asarray(d[k][0]).dtype.newbyteorder("="))
    a = a[
        (a.obs_time_tcb > 0)
        & np.isfinite(a.obs_time_bary_corr)
        & np.isfinite(a.parallax_factor_al)
    ].copy()
    timing(
        a,
        (
            a.obs_time_tcb.to_numpy(dtype=float)
            + a.obs_time_bary_corr.to_numpy(dtype=float)
        )
        / 8.64e13,
    )
    a["sina"] = np.sin(np.deg2rad(a.scan_pos_angle))
    a["cosa"] = np.cos(np.deg2rad(a.scan_pos_angle))
    a["use"] = (
        (a.ccd > 0)
        & a.used_by_agis_al
        & np.isfinite(a.centroid_pos_al)
        & np.isfinite(a.scan_pos_angle)
        & np.isfinite(a.centroid_pos_error_al)
        & (a.centroid_pos_error_al > 0)
    )
    a.sort_values("bjd_tcb", inplace=True)
    a.to_csv(root / "ast_ccd.csv", index=False)
    rows = []
    for tid, g in a.loc[a.use].groupby("transit_id"):
        w = g.centroid_pos_error_al.to_numpy(dtype=float) ** -2
        q = {
            k: np.average(g[k], weights=w)
            for k in (
                "dt_tcb",
                "sina",
                "cosa",
                "centroid_pos_al",
                "parallax_factor_al",
                "colour_factor_al",
            )
        }
        q["sigma_al"] = 1 / np.sqrt(w.sum())
        q["sigscatter"] = (
            np.std(g.centroid_pos_al, ddof=1) / np.sqrt(len(g))
            if len(g) > 1
            else np.nan
        )
        q["n_ccd"] = len(g)
        q["transit_id"] = int(tid)
        q["scan_pos_angle"] = np.rad2deg(np.arctan2(q["sina"], q["cosa"]))
        q["fov"] = 1 + ((int(tid) >> 15) & 3)
        q["ra0"] = g.ra0.iloc[0]
        q["dec0"] = g.dec0.iloc[0]
        rows.append(q)
    t = pd.DataFrame(rows)
    timing(t, t.dt_tcb + 2739.375)
    t.sort_values("bjd_tcb", inplace=True)
    t.to_csv(root / "ast_transit.csv", index=False)
    print("Astrometry: total/counted transits, valid AF, CCD counts, summary")
    print(
        len(d),
        len(t),
        a.use.sum(),
        t.n_ccd.value_counts().to_dict(),
        t[["sigma_al", "sigscatter", "centroid_pos_al", "bjd_tcb", "fov"]].describe(),
    )
    x = np.array(
        [
            t.sina,
            t.cosa,
            t.sina * t.dt_tcb / 365.25,
            t.cosa * t.dt_tcb / 365.25,
            t.parallax_factor_al,
        ]
    ).T
    print(
        "OLS single-star check:", np.linalg.lstsq(x, t.centroid_pos_al, rcond=None)[0]
    )


if __name__ == "__main__":
    for tic, sid in IDS.items():
        root = Path(__file__).resolve().parent / str(tic)
        if (root / "ast.fits").exists():
            ast(root, sid)
        if (root / "rv.fits").exists():
            rv(root, sid)
