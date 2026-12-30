"""Collapse native Gaia DR4 AF1–9 epoch astrometry and join calibrated CCD G."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

KEY = ["source_id", "transit_id"]
HERE = Path(__file__).resolve().parent
YEAR = 365.25 * 86400


def collapse(path):
    cols = KEY + [
        "obs_time_tcb",
        "obs_time_bary_corr",
        "scan_pos_angle",
        "parallax_factor_al",
        "zeta",
        "agis_source_excess_noise",
        "centroid_pos_al",
        "centroid_pos_error_al",
        "used_by_agis_al",
        "multipeak",
        "blended",
        "gates",
        "ac_rate",
    ]
    d = pd.read_parquet(path, columns=cols)
    assert not d.duplicated(KEY).any()

    def arr(k):
        return np.stack(d[k])[:, 1:].astype(float)

    t = arr("obs_time_tcb") * 1e-9
    dt = (t + d.obs_time_bary_corr.to_numpy()[:, None] * 1.0e-9) / YEAR - 7.5
    theta = np.deg2rad(arr("scan_pos_angle"))
    s, c = np.sin(theta), np.cos(theta)
    y = arr("centroid_pos_al")
    err = np.hypot(
        arr("centroid_pos_error_al"), d.agis_source_excess_noise.to_numpy()[:, None]
    )
    ok = (
        (arr("used_by_agis_al") == 1)
        & np.isfinite(y + dt + theta + err)
        & (err > 0)
        & (t > 0)
    )
    n = ok.sum(1)
    w = np.where(ok, 1 / np.maximum(err, 1.0e-10) ** 2, 0.0)
    wsum = w.sum(1)

    def avg(values):
        return np.where(ok, values * w, 0.0).sum(1) / np.maximum(wsum, 1.0e-30)

    tid = d.transit_id.to_numpy(dtype="int64")
    r = d[KEY].copy()
    r["t"] = t[:, 3]  # AF4 time at Gaia in TCB seconds from J2010.0, fixed strip
    r["fov"] = 1 + ((tid >> 15) & 3)
    r["row"] = (tid >> 12) & 7
    r["ac"] = d.zeta
    r["n_al"] = n
    r["eta"] = avg(y)
    r["err"] = 1.0 / np.sqrt(np.maximum(wsum, 1.0e-30))
    r["s"], r["c"], r["ts"], r["tc"] = avg(s), avg(c), avg(dt * s), avg(dt * c)
    r["pf"] = d.parallax_factor_al
    r["ac_rate"] = d.ac_rate
    r["bary"] = d.obs_time_bary_corr * 1.0e-9
    r["gated"] = np.any(ok & ((np.nan_to_num(arr("gates")).astype(int) & 15) > 0), 1)
    good = (
        (n >= 5)
        & ~d.multipeak
        & ~d.blended
        & np.isfinite(r[["t", "ac", "eta", "err", "pf", "bary"]]).all(axis=1)
        & (r.t > 1.0e8)
    )
    assert r.fov.isin([1, 2]).all() and r.row.between(1, 7).all()
    return r.loc[good].copy(), len(d)


def main(base):
    sel = pd.read_csv(HERE / "stars.csv")
    for f in ["LMC", "SMC"]:
        a, n = collapse(base / (f + "_epoch.parquet"))
        stars = sel[sel.field == f]
        assert set(a.source_id) <= set(stars.source_id)
        a = a.merge(stars, on="source_id", validate="many_to_one")
        print(f, n, "input AL transits,", len(a), "pass quality")
        a.to_parquet(base / (f + "_al.parquet"), index=False)
        g = pd.read_parquet(
            base / (f + "_ccd.parquet"),
            columns=KEY
            + ["af_obs_time", "af_flux", "af_flux_error", "phot_ccd_proc_flags"],
        )
        assert set(g.source_id) == set(stars.source_id) and not g.duplicated(KEY).any()
        t = np.stack(g.af_obs_time).astype(float)
        p = np.stack(g.af_flux).astype(float)
        e = np.stack(g.af_flux_error).astype(float)
        flags = np.stack(g.phot_ccd_proc_flags)[:, 1:10]
        assert t.shape == p.shape == e.shape == flags.shape and t.shape[1] == 9
        keep = np.isfinite(t + p + e) & (p > 0) & (e > 0) & (flags == 0)
        q = g[KEY].copy()
        q["n_g"] = ng = keep.sum(1)
        # Equal weighting within G avoids a small dependence of the weight on observed flux.
        q["mag"] = -2500 * np.log10(
            np.maximum(np.where(keep, p, 0).sum(1) / np.maximum(ng, 1), 1.0e-30)
        )
        q["af4"] = t[:, 3] * 86400.0
        b = a.merge(q[q.n_g >= 5], on=KEY, validate="one_to_one")
        b["dt_g"] = b.af4 - b.bary - b.t
        print(
            f,
            len(g),
            "input G,",
            g.source_id.nunique(),
            "stars, matched quality",
            len(b),
            "paired AF4 time difference (s)",
            b.dt_g.quantile([0, 0.01, 0.5, 0.99, 1]).round(5).to_list(),
        )
        assert b.dt_g.notna().mean() > 0.98 and b.dt_g.dropna().abs().max() < 0.001
        b.to_parquet(base / (f + "_joined.parquet"), index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
