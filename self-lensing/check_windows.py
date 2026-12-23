"""Gaia DR4 self-lensing window check, no period search or claimed event detection."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

root = Path(__file__).resolve().parent
data = root / "data"
out = root / "results"
out.mkdir(exist_ok=True)


def btjd(t):
    return (
        Time(2455197.5 + np.asarray(t, dtype="f8"), format="jd", scale="tcb").tdb.jd
        - 2457000
    )


def quant(x, w, p=0.5):
    ok = np.isfinite(x) & (w > 0)
    if not ok.any():
        return np.nan
    x, w = x[ok], w[ok]
    i = np.argsort(x)
    return np.interp(p, (w[i].cumsum() - 0.5 * w[i]) / w[i].sum(), x[i])


def orbit(m):
    if m.draws:
        return pd.read_csv(data / m.draws)
    b = abs(m.cosi) * m.a_au * 215.032 / m.R1
    tau = m.P / (2 * np.pi) * m.R1 / (m.a_au * 215.032)
    dur = 48 * tau * np.sqrt(max(0, 1 - b * b))
    return pd.DataFrame([{"P": m.P, "tc": m.tc, "b": b, "duration_h": dur}])


def analyse(m):
    d = fits.getdata(data / (m.source_id + ".fits"))
    assert np.all(d["source_id"] == int(m.source_id))
    obs = pd.DataFrame(
        {
            k: np.array(d[k], dtype="i8" if k in ["transit_id", "g_n_obs"] else "f8")
            for k in [
                "transit_id",
                "g_n_obs",
                "g_obs_time",
                "g_flux",
                "g_flux_error",
                "bp_flux",
                "rp_flux",
                "transit_proc_flags",
            ]
        }
    )
    obs = (
        obs.query("g_n_obs>0 and g_flux>0 and g_flux_error>0")
        .dropna(subset=["g_obs_time"])
        .sort_values("g_obs_time")
        .reset_index(drop=True)
    )
    t = obs["btjd"] = btjd(obs.g_obs_time)
    sig = obs["sigma_ppm"] = (
        np.hypot(obs.g_flux_error, m.extra_g_fov) / obs.g_flux * 1e6
    )
    obs["prev_gap_h"] = np.r_[np.nan, np.diff(t) * 24]
    obs["prev_delta_ppm"] = (obs.g_flux / obs.g_flux.shift(1) - 1) * 1e6
    obs["prev_delta_err_ppm"] = np.hypot(sig, sig.shift(1))
    df = orbit(m)
    results = []
    # Chunking the posterior avoids large temporary arrays in bulk use.
    for j in range(0, len(df), 2000):
        ss = df.iloc[j : j + 2000]
        p, tc, b, w = (
            ss[k].to_numpy()[:, None] for k in ["P", "tc", "b", "duration_h"]
        )
        n = np.rint((t - tc) / p)
        dt = t - tc - p * n
        hit = (np.abs(dt) * 24 < w / 2) & (b < 1)
        repeat = np.where(hit, n, -np.inf).max(1) > np.where(hit, n, np.inf).min(1)
        snr = np.full(len(ss), np.nan)
        if {"u", "tau", "A0"} <= set(ss):
            u, tau, A = (ss[k].to_numpy()[:, None] for k in ["u", "tau", "A0"])
            f = (
                A
                * (1 - u + u * np.sqrt(np.maximum(0, 1 - b * b - (dt / tau) ** 2)))
                * hit
            )
            snr = np.sqrt(((f / sig.to_numpy()[None, :]) ** 2).sum(1))
        results.append((dt, hit, repeat, snr))
    dt, hit, repeat, snr = [np.concatenate(r) for r in zip(*results)]
    cross = df.b.values < 1
    anyhit = hit.any(1)
    obs["delta_h_median"] = np.median(dt, axis=0) * 24
    obs["p_hit_if_cross"] = hit[cross].mean(0) if cross.any() else np.nan
    obs["p_hit"] = hit.mean(0)
    if "wt" in df:
        obs["p_hit_reweighted"] = (df.wt.values / df.wt.sum()) @ hit
    obs.to_csv(out / (m.name + "_visits.csv"), index=False)
    closest = obs.loc[abs(obs.delta_h_median).idxmin()]
    cpath = data / (m.source_id + "ccd.fits")
    if cpath.exists():
        c = fits.getdata(cpath)
        idx = int(
            np.where(c["transit_id"] == int(obs.at[closest.name, "transit_id"]))[0][0]
        )
        af = pd.DataFrame(
            {k: c[k][idx] for k in ["af_obs_time", "af_flux", "af_flux_error"]}
        )
        af["delta_s"] = (af.af_obs_time - closest.g_obs_time) * 86400
        af["AF"] = np.arange(len(af)) + 1
        af.to_csv(out / (m.name + "_nearest_AF.csv"), index=False)
    rvpath = data / (m.source_id + "rv.fits")
    if rvpath.exists() and not m.draws:
        rv = fits.getdata(rvpath)
        phase = (btjd(rv["obs_time_rv"]) - m.tc) / m.P
        y = rv["radial_velocity"] - m.gamma
        v = -m.K * np.sin(2 * np.pi * phase)
        print(
            m.name,
            "RV sign check, circular approx, residual scatter (right/reversed) km/s",
            round(np.nanstd(y - v), 2),
            round(np.nanstd(y + v), 2),
        )
    for kind in (
        ["Gaia", "Gaia_TESS_five_pixel"]
        if "wt" in df
        else ["posterior_equal" if m.draws else "published_nominal"]
    ):
        weights = (
            df.wt.values.copy() if kind == "Gaia_TESS_five_pixel" else np.ones(len(df))
        )
        weights /= weights.sum()
        px = weights @ cross
        yield {
            "target": m.name,
            "model": kind,
            "visits": len(t),
            "trials": len(df),
            "p_cross": px,
            "median_duration_if_cross_h": quant(df.duration_h.values, weights * cross),
            "p_visit_any": weights @ anyhit,
            "p_visit_if_cross": weights @ anyhit / px if px else np.nan,
            "p_two_conjunctions_if_cross": weights @ repeat / px if px else np.nan,
            "nearest_dt_equalweights_h": closest.delta_h_median,
            "median_sigma_ppm": np.median(sig),
            "median_ideal_snr_if_hit": quant(snr, weights * anyhit),
            "max_ideal_snr": snr.max(),
        }


if __name__ == "__main__":
    targets = pd.read_csv(
        data / "targets.csv", dtype={"source_id": str}, keep_default_na=False
    )
    r = pd.DataFrame([a for m in targets.itertuples() for a in analyse(m)])
    r.to_csv(out / "coverage.csv", index=False)
    print(r.round(6).to_string(index=False))
