#!/usr/bin/env python3
"""
Gaia DR4 Supernova Cross-Match, Calibration & Null-Control Pipeline (v3)

Key upgrades over v2:
  - Configurable baseline exclusion window (--base-pre-days 120 --base-post-days 450)
    preventing slow-rising SLSNe/TDEs (e.g., SN2016aps at -68.55 d) from contaminating
    the quiescent host baseline.
  - Supports batch TNS CSV columns: sn_name, ra_sn, dec_sn, disc_mjd[, type_lit, niche]
    (also accepts target_name, ra, dec, disc_mjd).
  - Exact 64-bit integer source_id preservation throughout (never float-rounded).
  - Chunked, cached DATAMODEL_STANDARD DataLink EPOCH_PHOTOMETRY retrieval with retry.
  - Pre-discovery / early-rise (-base_pre_days <= dt_days < 0) scan-doublet counting
    (106.5 min cadence) and t0-bracket recording (last baseline vs. first significant det).
  - Shifted off-event null controls for every source with >= 3 baseline transits.
  - Explicit non-detection / recovery bucketing in the summary CSV.
"""

import argparse
import os
import time
import warnings
import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

warnings.filterwarnings("ignore")

DR4_ZP_VEGA = {
    "g":  25.623715,
    "bp": 25.331338,
    "rp": 24.774657,
}

SEARCH_RADIUS_ARCSEC = 2.5
GAIA_TIME_OFFSET_MJD = 55197.0
SN_WIN_MIN, SN_WIN_MAX = -30.0, 240.0
NULL_WIN_LEN = SN_WIN_MAX - SN_WIN_MIN  # 270 d
NULL_WIN_STEP = 135.0
USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


def configure_gaia():
    Gaia.ROW_LIMIT = -1
    for attr in ("_session", "session"):
        if hasattr(Gaia, attr) and hasattr(getattr(Gaia, attr), "headers"):
            getattr(Gaia, attr).headers["User-Agent"] = USER_AGENT


def run_query(query: str, label: str = "query", max_retries: int = 5):
    for attempt in range(1, max_retries + 1):
        try:
            job = Gaia.launch_job_async(query) if attempt >= 3 else Gaia.launch_job(query)
            return job.get_results()
        except Exception as exc:
            msg = str(exc).replace("\n", " ")[:150]
            print(f"  [{label}] attempt {attempt}/{max_retries} failed: {msg}")
            if attempt == max_retries:
                raise
            time.sleep(2 * attempt)


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    cos_s = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.degrees(np.arccos(np.clip(cos_s, -1.0, 1.0))) * 3600.0)


def flux_to_mag(flux, band):
    if pd.isna(flux) or flux <= 0:
        return np.nan
    return float(DR4_ZP_VEGA[band] - 2.5 * np.log10(flux))


def flux_err_to_mag_err(flux, flux_err):
    if pd.isna(flux) or pd.isna(flux_err) or flux <= 0 or flux_err < 0:
        return np.nan
    return float(1.0857362047581294 * flux_err / flux)


def robust_sigma(vals):
    arr = np.asarray(vals, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2:
        return np.nan
    med = np.median(arr)
    return float(1.4826 * np.median(np.abs(arr - med)))


def count_doublets(dt_vals, max_gap_days=0.25):
    vals = sorted([float(x) for x in dt_vals if pd.notna(x)])
    if not vals:
        return 0
    groups = 1
    for i in range(1, len(vals)):
        if vals[i] - vals[i - 1] > max_gap_days:
            groups += 1
    return groups


def load_targets(input_csv):
    tdf = pd.read_csv(input_csv)
    rename_map = {"sn_name": "target_name", "ra_sn": "ra", "dec_sn": "dec"}
    tdf = tdf.rename(columns={k: v for k, v in rename_map.items() if k in tdf.columns})
    for col in ("target_name", "ra", "dec", "disc_mjd"):
        if col not in tdf.columns:
            raise ValueError(f"Missing required column: {col}")
    if "type_lit" not in tdf.columns:
        tdf["type_lit"] = ""
    if "niche" not in tdf.columns:
        tdf["niche"] = "tns_batch"
    return tdf[["target_name", "ra", "dec", "disc_mjd", "type_lit", "niche"]].copy()


def fetch_task12(targets_df, radius_arcsec=SEARCH_RADIUS_ARCSEC, batch_size=20):
    radius_deg = radius_arcsec / 3600.0
    matched_parts = []
    env_parts = []

    for start in range(0, len(targets_df), batch_size):
        chunk = targets_df.iloc[start : start + batch_size]
        or_clauses = " OR ".join(
            f"1 = CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {radius_deg:.10f}))"
            for r in chunk.itertuples()
        )
        q_cone = f"""
        SELECT
            a.source_id, a.ra, a.dec, a.in_gaia_source,
            a.parallax, a.parallax_error, a.parallax_over_error, a.ruwe,
            a.ipd_frac_multi_peak, a.ipd_frac_odd_win, a.ipd_gof_harmonic_amplitude,
            a.spurious_class, a.raw_g_mean_mag, a.matched_transits, a.verified_transits,
            a.blended, a.blended_transits, a.duplicated_source
        FROM gaiadr4.all_source_astrometry AS a
        WHERE {or_clauses}
        """
        astro_df = run_query(q_cone, f"cone_astro_{start}").to_pandas()
        astro_df["source_id"] = astro_df["source_id"].astype(str)
        for _, row in astro_df.iterrows():
            for t in chunk.itertuples():
                sep = ang_sep_arcsec(row["ra"], row["dec"], t.ra, t.dec)
                if sep <= radius_arcsec + 0.01:
                    rec = row.to_dict()
                    rec.update(
                        target_name=t.target_name, target_ra=t.ra, target_dec=t.dec,
                        disc_mjd=t.disc_mjd, type_lit=t.type_lit, niche=t.niche, sep_arcsec=sep,
                    )
                    matched_parts.append(rec)

        env_or = " OR ".join(
            f"1 = CONTAINS(POINT('ICRS', e.ra, e.dec), CIRCLE('ICRS', {r.ra}, {r.dec}, {radius_deg:.10f}))"
            for r in chunk.itertuples()
        )
        q_env = f"""
        SELECT e.source_id, e.ra, e.dec, e.parent_source_id, e.distance_to_parent_source,
               e.parent_env_flag, e.astrometry_origin, e.phot_g_mean_mag, e.phot_g_n_obs
        FROM gaiadr4.gaia_source_environment AS e
        WHERE {env_or}
        """
        env_parts.append(run_query(q_env, f"cone_env_{start}").to_pandas())

    matched_df = pd.DataFrame(matched_parts)
    env_df = pd.concat(env_parts, ignore_index=True) if env_parts else pd.DataFrame()
    if len(matched_df) == 0:
        return matched_df, env_df, pd.DataFrame()

    sids = sorted(matched_df["source_id"].astype(str).unique().tolist())
    sid_list = ",".join(sids)

    def q_sid(sql, lbl):
        df = run_query(sql, lbl).to_pandas()
        if "source_id" in df.columns:
            df["source_id"] = df["source_id"].astype(str)
        return df

    phot_df = q_sid(f"""
        SELECT source_id, phot_g_mean_mag, phot_g_mean_flux, phot_g_mean_flux_error,
               phot_g_mean_flux_over_error, phot_g_n_obs, phot_g_n_outlier,
               phot_g_flux_median, phot_g_flux_mad, phot_g_stetson_index,
               unreliable_g, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp
        FROM gaiadr4.all_source_photometry
        WHERE source_id IN ({sid_list})
    """, "phot")

    flags_df = q_sid(f"""
        SELECT source_id, has_epoch_photometry, has_epoch_astrometry, has_epoch_image,
               has_epoch_xp, phot_variable_flag, phot_variable_best_class,
               phot_variable_score, in_galaxy_candidates, in_qso_candidates, sea_env_flag
        FROM gaiadr4.all_source_flags
        WHERE source_id IN ({sid_list})
    """, "flags")

    sa_df = q_sid(f"""
        SELECT source_id, name AS alert_name, transit_id AS alert_transit_id
        FROM gaiadr4.science_alerts
        WHERE source_id IN ({sid_list})
    """, "science_alerts")

    mix_df = run_query(f"""
        SELECT alert_source_id, mixed_in_source_id
        FROM gaiadr4.alerts_mixedin_sourceids
        WHERE alert_source_id IN ({sid_list}) OR mixed_in_source_id IN ({sid_list})
    """, "mixedin").to_pandas()

    vari_df = q_sid(f"""
        SELECT source_id, classifier_name, classifier_best_class_name,
               classifier_best_class_prob, prob_sn, prob_agn, prob_galaxy,
               prob_cv, prob_microlensing
        FROM gaiadr4.vari_classifier_result
        WHERE source_id IN ({sid_list}) AND classifier_name = 'Ovr'
    """, "vari")

    sp_df = q_sid(f"""
        SELECT source_id, phot_g_corr_ipd, phot_g_corr_exf, phot_g_freq_sde,
               phot_g_freq_fap, phot_g_scanangle_f2, astro_scanangle_f2
        FROM gaiadr4.spurious_signal
        WHERE source_id IN ({sid_list})
    """, "spurious")

    merged = (
        matched_df.merge(phot_df, on="source_id", how="left")
        .merge(flags_df, on="source_id", how="left")
        .merge(vari_df, on="source_id", how="left")
        .merge(sp_df, on="source_id", how="left")
    )
    if len(sa_df):
        sa_agg = sa_df.groupby("source_id").agg(
            alert_name=("alert_name", lambda x: ";".join(sorted(set(x.dropna().astype(str))))),
            alert_count=("alert_transit_id", "count"),
        ).reset_index()
        merged = merged.merge(sa_agg, on="source_id", how="left")
    else:
        merged["alert_name"] = ""
        merged["alert_count"] = 0

    return merged, env_df, mix_df


def fetch_epochs_cached(dl_ids, cache_dir, chunk_size=10):
    cache_path = os.path.join(cache_dir, "step3_all_epochs.csv") if cache_dir else None
    if cache_path and os.path.exists(cache_path):
        cached_df = pd.read_csv(cache_path, dtype={"source_id": str})
        have_ids = set(cached_df["source_id"].astype(str).unique())
    else:
        cached_df = pd.DataFrame()
        have_ids = set()

    need_ids = sorted(set(str(i) for i in dl_ids) - have_ids)
    failed_ids = []
    if not need_ids:
        print(f"All {len(dl_ids)} source_id(s) loaded from cache: {cache_path}")
        return cached_df, failed_ids

    print(f"Fetching DataLink EPOCH_PHOTOMETRY for {len(need_ids)} uncached source_id(s) (chunks of {chunk_size})...")
    for start in range(0, len(need_ids), chunk_size):
        chunk = need_ids[start : start + chunk_size]
        t0 = time.time()
        ok = False
        for attempt in range(1, 3):
            try:
                datalink = Gaia.load_data(
                    ids=chunk,
                    data_release="Gaia DR4",
                    data_structure="DATAMODEL_STANDARD",
                    retrieval_type="EPOCH_PHOTOMETRY",
                    format="votable",
                    valid_data=False,
                )
                new_frames = []
                for key, val in datalink.items():
                    tables = val if isinstance(val, list) else [val]
                    sid_str = str(key).split("_")[-1].split(".")[0]
                    for obj in tables:
                        tbl = obj.to_table() if hasattr(obj, "to_table") else obj
                        if len(tbl) == 0:
                            continue
                        df_k = tbl.to_pandas()
                        for col in df_k.columns:
                            if df_k[col].dtype == object:
                                df_k[col] = df_k[col].apply(
                                    lambda x: x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else x
                                )
                        df_k["source_id"] = sid_str
                        df_k["datalink_key"] = str(key)
                        new_frames.append(df_k)
                if new_frames:
                    new_df = pd.concat(new_frames, ignore_index=True)
                    cached_df = pd.concat([cached_df, new_df], ignore_index=True) if len(cached_df) else new_df
                    if cache_path:
                        cached_df.to_csv(cache_path, index=False)
                print(f"  Chunk {start}-{start+len(chunk)-1}: retrieved {len(datalink)} tables in {time.time()-t0:.1f}s")
                ok = True
                break
            except Exception as exc:
                print(f"  Chunk {start} attempt {attempt} failed: {str(exc).replace(chr(10),' ')[:140]}")
                time.sleep(3 * attempt)
        if not ok:
            failed_ids.extend(chunk)
    return cached_df, failed_ids


def compute_host_sub_metrics(sub_win, sub_base, band="g"):
    fcol, ecol = f"{band}_flux", f"{band}_flux_error"
    bw = sub_win[sub_win[fcol].notna() & (sub_win[fcol] > 0)]
    bb = sub_base[sub_base[fcol].notna() & (sub_base[fcol] > 0)]
    n_b, n_w = len(bb), len(bw)

    if n_b >= 1:
        base_med = float(bb[fcol].median())
        base_sig = robust_sigma(bb[fcol].values)
    else:
        base_med = base_sig = np.nan

    if n_w >= 1:
        pk = bw.loc[bw[fcol].idxmax()]
        pk_flux = float(pk[fcol])
        pk_err = float(pk[ecol]) if pd.notna(pk[ecol]) else np.nan
        pk_dt = float(pk["dt_days"])
        pk_mjd = float(pk["mjd"])
        pk_mag = float(pk[f"{band}_mag"]) if pd.notna(pk[f"{band}_mag"]) else flux_to_mag(pk_flux, band)
    else:
        pk_flux = pk_err = pk_dt = pk_mjd = pk_mag = np.nan

    if pd.notna(pk_flux) and pd.notna(base_med):
        dflux = pk_flux - base_med
        noise_terms = []
        if pd.notna(pk_err):
            noise_terms.append(pk_err ** 2)
        if pd.notna(base_sig) and base_sig > 0:
            noise_terms.append(base_sig ** 2)
        comb_err = float(np.sqrt(sum(noise_terms))) if noise_terms else np.nan
        snr = float(dflux / comb_err) if (pd.notna(comb_err) and comb_err > 0) else np.nan
        iso_mag = flux_to_mag(dflux, band)
        iso_mag_err = flux_err_to_mag_err(dflux, comb_err)
    else:
        dflux = comb_err = snr = iso_mag = iso_mag_err = np.nan

    return {
        "n_win": n_w, "n_base": n_b,
        "base_med": base_med, "base_sig": base_sig,
        "pk_dt": pk_dt, "pk_mjd": pk_mjd, "pk_mag": pk_mag,
        "pk_flux": pk_flux, "pk_err": pk_err,
        "dflux": dflux, "comb_err": comb_err, "snr": snr,
        "iso_mag": iso_mag, "iso_mag_err": iso_mag_err,
    }


def run_null_controls(sub_g, target_name, source_id, niche, sep_arcsec, base_excl_min, base_excl_max):
    off = sub_g[(sub_g["dt_days"] < base_excl_min) | (sub_g["dt_days"] > base_excl_max)].copy()
    if len(off) < 3:
        return []
    dt_min, dt_max = float(off["dt_days"].min()), float(off["dt_days"].max())
    rows = []
    w_start = dt_min
    while w_start + NULL_WIN_LEN <= dt_max + 1.0:
        w_end = w_start + NULL_WIN_LEN
        if not (w_end < base_excl_min or w_start > base_excl_max):
            w_start += NULL_WIN_STEP
            continue
        in_w = off[(off["dt_days"] >= w_start) & (off["dt_days"] <= w_end)]
        in_b = off[(off["dt_days"] < w_start) | (off["dt_days"] > w_end)]
        if len(in_w) >= 1 and len(in_b) >= 3:
            m = compute_host_sub_metrics(in_w, in_b, band="g")
            rows.append({
                "target_name": target_name,
                "source_id": str(source_id),
                "niche": niche,
                "sep_arcsec": round(float(sep_arcsec), 4),
                "null_win_start_d": round(w_start, 1),
                "null_win_end_d": round(w_end, 1),
                "n_null_win": m["n_win"],
                "n_null_base": m["n_base"],
                "null_base_med_flux": round(m["base_med"], 2) if pd.notna(m["base_med"]) else np.nan,
                "null_base_mad_sigma": round(m["base_sig"], 2) if pd.notna(m["base_sig"]) else np.nan,
                "null_peak_dt_d": round(m["pk_dt"], 2) if pd.notna(m["pk_dt"]) else np.nan,
                "null_dflux": round(m["dflux"], 2) if pd.notna(m["dflux"]) else np.nan,
                "null_peak_snr": round(m["snr"], 2) if pd.notna(m["snr"]) else np.nan,
            })
        w_start += NULL_WIN_STEP
    return rows


def main():
    parser = argparse.ArgumentParser(description="Gaia DR4 Supernova Batch Pipeline v3")
    parser.add_argument("--input-csv", required=True)
    parser.add_argument("--radius-arcsec", type=float, default=SEARCH_RADIUS_ARCSEC)
    parser.add_argument("--base-pre-days", type=float, default=120.0, help="Pre-discovery baseline exclusion (days)")
    parser.add_argument("--base-post-days", type=float, default=450.0, help="Post-discovery baseline exclusion (days)")
    parser.add_argument("--cache-dir", default=None)
    parser.add_argument("--out-dir", default=".")
    args = parser.parse_args()

    base_excl_min = -abs(args.base_pre_days)
    base_excl_max = abs(args.base_post_days)

    os.makedirs(args.out_dir, exist_ok=True)
    if args.cache_dir:
        os.makedirs(args.cache_dir, exist_ok=True)

    configure_gaia()
    targets_df = load_targets(args.input_csv)
    print(f"Loaded {len(targets_df)} targets; baseline exclusion window = [{base_excl_min:.0f}, +{base_excl_max:.0f}] d.")

    merged, env_df, mix_df = fetch_task12(targets_df, radius_arcsec=args.radius_arcsec)
    print(f"Task 1 & 2: {len(merged)} matched source_id(s) across {merged['target_name'].nunique() if len(merged) else 0} target(s); env={len(env_df)}, mixedin={len(mix_df)}.")

    dl_ids = set()
    if len(merged):
        dl_ids.update(merged.loc[merged["has_epoch_photometry"] == True, "source_id"].astype(str))
    if len(mix_df):
        dl_ids.update(mix_df["alert_source_id"].dropna().astype(str))
        dl_ids.update(mix_df["mixed_in_source_id"].dropna().astype(str))

    epochs, failed_ids = fetch_epochs_cached(dl_ids, args.cache_dir, chunk_size=10)
    if failed_ids:
        print(f"WARNING: {len(failed_ids)} source_id(s) failed DataLink fetch: {failed_ids}")

    meta_cols = [
        "source_id", "target_name", "type_lit", "niche", "disc_mjd", "sep_arcsec",
        "in_gaia_source", "has_epoch_photometry", "alert_name",
        "phot_variable_flag", "classifier_best_class_name", "prob_sn",
        "phot_g_corr_ipd", "phot_g_corr_exf", "ruwe",
    ]
    ep = epochs.merge(merged[meta_cols], on="source_id", how="inner")
    ep["g_mjd"] = ep["g_obs_time"] + GAIA_TIME_OFFSET_MJD
    ep["bp_mjd"] = ep["bp_obs_time"] + GAIA_TIME_OFFSET_MJD
    ep["rp_mjd"] = ep["rp_obs_time"] + GAIA_TIME_OFFSET_MJD
    ep["mjd"] = ep["g_mjd"].fillna(ep["bp_mjd"]).fillna(ep["rp_mjd"])
    ep["dt_days"] = ep["mjd"] - ep["disc_mjd"]

    def classify_window(dt):
        if pd.isna(dt):
            return "unknown"
        if SN_WIN_MIN <= dt <= SN_WIN_MAX:
            return "sn_window"
        if dt < base_excl_min or dt > base_excl_max:
            return "host_baseline"
        return "intermediate"

    ep["window_class"] = ep["dt_days"].apply(classify_window)
    ep["g_valid"] = ep["g_flux"].notna() & (ep["g_flux"] > 0) & ep["g_mjd"].notna()
    ep["high_ipd_corr"] = ep["phot_g_corr_ipd"].abs() > 0.3
    ep["high_exf_corr"] = ep["phot_g_corr_exf"].abs() > 0.3

    summary_rows, null_rows, transit_parts = [], [], []
    failed_set = set(str(x) for x in failed_ids)

    for _, src in merged.sort_values(["target_name", "sep_arcsec"]).iterrows():
        sid = str(src["source_id"])
        sub = ep[(ep["source_id"] == sid) & ep["g_valid"]].sort_values("dt_days").copy()
        sub_win = sub[sub["window_class"] == "sn_window"]
        sub_base = sub[sub["window_class"] == "host_baseline"]

        mg = compute_host_sub_metrics(sub_win, sub_base, "g")
        mbp = compute_host_sub_metrics(sub_win, sub_base, "bp")
        mrp = compute_host_sub_metrics(sub_win, sub_base, "rp")

        for b, m in (("g", mg), ("bp", mbp), ("rp", mrp)):
            if pd.notna(m["base_med"]):
                sub[f"dF_{b}"] = sub[f"{b}_flux"] - m["base_med"]
                sub[f"iso_{b}_mag"] = [flux_to_mag(x, b) for x in sub[f"dF_{b}"]]
            else:
                sub[f"dF_{b}"] = np.nan
                sub[f"iso_{b}_mag"] = np.nan
        sub["iso_bp_rp"] = sub["iso_bp_mag"] - sub["iso_rp_mag"]
        transit_parts.append(sub)

        # Pre-discovery / early-rise diagnostics (-base_pre_days <= dt < 0)
        pre_win = sub[(sub["dt_days"] >= base_excl_min) & (sub["dt_days"] < 0.0)]
        n_pre = len(pre_win)
        n_pre_dbl = count_doublets(pre_win["dt_days"].values)

        if pd.notna(mg["base_med"]):
            b_sig = mg["base_sig"] if pd.notna(mg["base_sig"]) else 0.0
            sub["epoch_snr"] = (sub["g_flux"] - mg["base_med"]) / np.sqrt(sub["g_flux_error"].fillna(0.0) ** 2 + b_sig ** 2)
            sig_rows = sub[(sub["epoch_snr"] >= 5.0) & (sub["dt_days"] >= base_excl_min)]
        else:
            sub["epoch_snr"] = np.nan
            sig_rows = sub[sub["dt_days"] >= 0.0]

        if len(sig_rows):
            fs = sig_rows.iloc[0]
            fs_dt = float(fs["dt_days"])
            fs_mag = float(fs["g_mag"])
            fs_iso = float(fs["iso_g_mag"]) if pd.notna(fs["iso_g_mag"]) else np.nan
            fs_df = float(fs["dF_g"]) if pd.notna(fs["dF_g"]) else np.nan
            fs_snr = float(fs["epoch_snr"]) if pd.notna(fs["epoch_snr"]) else np.nan
        else:
            fs_dt = fs_mag = fs_iso = fs_df = fs_snr = np.nan

        cutoff = min(0.0, fs_dt) if pd.notna(fs_dt) else 0.0
        pre_nondet = sub[sub["dt_days"] < cutoff]
        if pd.notna(mg["base_med"]):
            pre_nondet = pre_nondet[pre_nondet["epoch_snr"] < 5.0]
        if len(pre_nondet):
            lb = pre_nondet.iloc[-1]
            lb_dt, lb_mag = float(lb["dt_days"]), float(lb["g_mag"])
        else:
            lb_dt = lb_mag = np.nan
        t0_bracket = (fs_dt - lb_dt) if (pd.notna(fs_dt) and pd.notna(lb_dt)) else np.nan

        iso_bp_rp_peak = (
            mbp["iso_mag"] - mrp["iso_mag"]
            if (pd.notna(mbp["iso_mag"]) and pd.notna(mrp["iso_mag"]))
            else np.nan
        )

        # Bucket status
        if sid in failed_set:
            bucket = "datalink_failed"
        elif mg["n_win"] == 0:
            bucket = "dr4_match_no_sn_window_transit"
        elif mg["n_base"] == 0:
            bucket = "dr4_match_sn_window_no_baseline"
        elif pd.notna(mg["snr"]) and mg["snr"] >= 5.0:
            bucket = "detected_host_sub_ge_5sig"
        else:
            bucket = "dr4_match_sn_window_below_5sig"

        caveats = []
        if mg["n_base"] < 3:
            caveats.append(f"G_base={mg['n_base']}<3")
        if mbp["n_base"] < 3:
            caveats.append(f"BP_base={mbp['n_base']}<3")
        if mrp["n_base"] < 3:
            caveats.append(f"RP_base={mrp['n_base']}<3")
        if pd.notna(src["phot_g_corr_ipd"]) and abs(src["phot_g_corr_ipd"]) > 0.3:
            caveats.append("high_ipd_corr")
        if pd.notna(src["phot_g_corr_exf"]) and abs(src["phot_g_corr_exf"]) > 0.3:
            caveats.append("high_exf_corr")

        src_nulls = run_null_controls(
            sub, src["target_name"], sid, src["niche"], src["sep_arcsec"], base_excl_min, base_excl_max
        )
        null_rows.extend(src_nulls)
        null_snrs = [r["null_peak_snr"] for r in src_nulls if pd.notna(r["null_peak_snr"])]

        summary_rows.append({
            "target_name": src["target_name"],
            "type_lit": src["type_lit"],
            "niche": src["niche"],
            "source_id": sid,
            "sep_arcsec": round(float(src["sep_arcsec"]), 4),
            "disc_mjd": src["disc_mjd"],
            "bucket": bucket,
            "in_gaia_source": src["in_gaia_source"],
            "alert_name": src["alert_name"] if pd.notna(src["alert_name"]) else "",
            "vari_best_class": src["classifier_best_class_name"] if pd.notna(src["classifier_best_class_name"]) else "",
            "prob_sn": round(float(src["prob_sn"]), 6) if pd.notna(src["prob_sn"]) else np.nan,
            "ruwe": round(float(src["ruwe"]), 3) if pd.notna(src["ruwe"]) else np.nan,
            "phot_g_corr_ipd": round(float(src["phot_g_corr_ipd"]), 4) if pd.notna(src["phot_g_corr_ipd"]) else np.nan,
            "phot_g_corr_exf": round(float(src["phot_g_corr_exf"]), 4) if pd.notna(src["phot_g_corr_exf"]) else np.nan,
            "n_g_total": len(sub),
            "n_sn_win": mg["n_win"],
            "n_g_base": mg["n_base"],
            "n_bp_base": mbp["n_base"],
            "n_rp_base": mrp["n_base"],
            "sn_peak_dt_d": round(mg["pk_dt"], 2) if pd.notna(mg["pk_dt"]) else np.nan,
            "sn_peak_g_mag": round(mg["pk_mag"], 3) if pd.notna(mg["pk_mag"]) else np.nan,
            "base_med_g_mag": round(flux_to_mag(mg["base_med"], "g"), 3) if pd.notna(mg["base_med"]) else np.nan,
            "dF_g_peak": round(mg["dflux"], 2) if pd.notna(mg["dflux"]) else np.nan,
            "iso_g_peak_mag": round(mg["iso_mag"], 3) if pd.notna(mg["iso_mag"]) else np.nan,
            "iso_g_peak_err": round(mg["iso_mag_err"], 3) if pd.notna(mg["iso_mag_err"]) else np.nan,
            "host_sub_peak_snr_g": round(mg["snr"], 2) if pd.notna(mg["snr"]) else np.nan,
            "iso_bp_peak_mag": round(mbp["iso_mag"], 3) if pd.notna(mbp["iso_mag"]) else np.nan,
            "iso_rp_peak_mag": round(mrp["iso_mag"], 3) if pd.notna(mrp["iso_mag"]) else np.nan,
            "iso_bp_rp_peak": round(iso_bp_rp_peak, 3) if pd.notna(iso_bp_rp_peak) else np.nan,
            "n_pre_disc": n_pre,
            "n_pre_disc_doublets": n_pre_dbl,
            "last_base_before_disc_dt_d": round(lb_dt, 2) if pd.notna(lb_dt) else np.nan,
            "last_base_before_disc_g_mag": round(lb_mag, 3) if pd.notna(lb_mag) else np.nan,
            "first_sig_det_dt_d": round(fs_dt, 2) if pd.notna(fs_dt) else np.nan,
            "first_sig_det_g_mag": round(fs_mag, 3) if pd.notna(fs_mag) else np.nan,
            "first_sig_det_iso_g_mag": round(fs_iso, 3) if pd.notna(fs_iso) else np.nan,
            "first_sig_det_snr": round(fs_snr, 2) if pd.notna(fs_snr) else np.nan,
            "t0_bracket_days": round(t0_bracket, 2) if pd.notna(t0_bracket) else np.nan,
            "n_null_windows": len(null_snrs),
            "null_max_snr": round(float(np.max(null_snrs)), 2) if null_snrs else np.nan,
            "null_n_ge_5": int(sum(s >= 5.0 for s in null_snrs)),
            "caveats": ";".join(caveats),
        })

    matched_targets = set(merged["target_name"].unique()) if len(merged) else set()
    for t in targets_df.itertuples():
        if t.target_name not in matched_targets:
            summary_rows.append({
                "target_name": t.target_name,
                "type_lit": t.type_lit,
                "niche": t.niche,
                "source_id": "",
                "sep_arcsec": np.nan,
                "disc_mjd": t.disc_mjd,
                "bucket": "no_dr4_source_within_2.5arcsec",
                "in_gaia_source": False,
                "alert_name": "",
                "n_g_total": 0, "n_sn_win": 0, "n_g_base": 0,
                "n_pre_disc": 0, "n_pre_disc_doublets": 0,
                "n_null_windows": 0, "null_n_ge_5": 0,
                "caveats": "no_match_within_2.5arcsec",
            })

    summary_df = pd.DataFrame(summary_rows)
    null_df = pd.DataFrame(null_rows)
    transits_df = pd.concat(transit_parts, ignore_index=True) if transit_parts else pd.DataFrame()

    t_cols = [
        "target_name", "type_lit", "niche", "source_id", "sep_arcsec", "window_class",
        "transit_id", "g_mjd", "dt_days", "g_n_obs",
        "g_flux", "g_flux_error", "g_flux_over_error", "g_mag", "dF_g", "iso_g_mag",
        "bp_flux", "bp_flux_error", "bp_mag", "dF_bp", "iso_bp_mag",
        "rp_flux", "rp_flux_error", "rp_mag", "dF_rp", "iso_rp_mag", "iso_bp_rp",
        "transit_acq_flags", "transit_proc_flags",
        "phot_g_corr_ipd", "phot_g_corr_exf", "high_ipd_corr", "high_exf_corr",
    ]
    if len(transits_df):
        transits_df = transits_df[[c for c in t_cols if c in transits_df.columns]].sort_values(
            ["target_name", "sep_arcsec", "dt_days"]
        )

    summary_df.to_csv(os.path.join(args.out_dir, "gaia_dr4_sn_v3_summary.csv"), index=False)
    null_df.to_csv(os.path.join(args.out_dir, "gaia_dr4_sn_v3_null_controls.csv"), index=False)
    transits_df.to_csv(os.path.join(args.out_dir, "gaia_dr4_sn_v3_transits.csv"), index=False)

    print(f"\n=== V3 PIPELINE COMPLETE ===")
    print(f"Summary rows: {len(summary_df)} | Null windows: {len(null_df)} | Transits: {len(transits_df)}")
    print("Bucket counts (unique targets):")
    tgt_b = summary_df.sort_values("n_sn_win", ascending=False).drop_duplicates("target_name")
    print(tgt_b["bucket"].value_counts().to_string())


if __name__ == "__main__":
    main()
