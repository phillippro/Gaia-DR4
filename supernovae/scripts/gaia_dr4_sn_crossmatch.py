#!/usr/bin/env python3
"""
Gaia DR4 Known Supernova Cross-Match & Epoch Photometry Extraction (Tasks 1, 2, 3)

Queries the ESA Gaia Archive (gea.esac.esa.int) via astroquery.gaia:
  - Task 1 & 2: Two-stage ADQL cone search (2.5" radius) on gaiadr4.all_source_astrometry
    joined by source_id with all_source_photometry, all_source_flags, science_alerts,
    alerts_mixedin_sourceids, vari_classifier_result (classifier_name = 'Ovr'), and
    spurious_signal; plus secondary check on gaiadr4.gaia_source_environment.
  - Task 3: DataLink EPOCH_PHOTOMETRY (DATAMODEL_STANDARD, VOTable) retrieval for all
    matched source_ids with has_epoch_photometry = true (plus any linked alert/mixed-in IDs),
    time conversion (t + 55197.0 -> MJD), active SN window (-30 to +240 d) vs host baseline
    (< -60 or > +450 d) metrics, and CSV exports.
"""

import time
import warnings
import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

warnings.filterwarnings("ignore")

TARGETS = [
    ("AT2017kjm", 204.666796,  61.749228, 58000.0),
    ("SN2017eaw", 308.684542,  60.193306, 57887.0),
    ("SN2018gv",  121.394208, -11.437861, 58133.0),
    ("SN2016aps", 154.759917,  74.706889, 57440.0),
    ("AT2015gb",  310.354708, -61.314222, 57357.0),
]

SEARCH_RADIUS_ARCSEC = 2.5
SEARCH_RADIUS_DEG = SEARCH_RADIUS_ARCSEC / 3600.0
GAIA_TIME_OFFSET_MJD = 55197.0
SN_WIN_MIN, SN_WIN_MAX = -30.0, 240.0

Gaia.ROW_LIMIT = -1


def run_query(query: str, label: str = "query", max_retries: int = 5):
    """Run ADQL query with retry and async fallback on HTTP 503 overload."""
    for attempt in range(1, max_retries + 1):
        try:
            job = Gaia.launch_job_async(query) if attempt >= 3 else Gaia.launch_job(query)
            return job.get_results()
        except Exception as exc:
            print(f"  [{label}] attempt {attempt}/{max_retries} failed: {str(exc)[:140]}")
            if attempt == max_retries:
                raise
            time.sleep(2 * attempt)


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    """Spherical angular separation in arcseconds."""
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    cos_s = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.degrees(np.arccos(np.clip(cos_s, -1.0, 1.0))) * 3600.0)


def main():
    # --- Task 1: Fast cone search on gaiadr4.all_source_astrometry ---
    or_clauses = " OR ".join(
        f"1 = CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', {ra}, {dec}, {SEARCH_RADIUS_DEG:.10f}))"
        for _, ra, dec, _ in TARGETS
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
    print("Task 1: Cone search on gaiadr4.all_source_astrometry...")
    astro_df = run_query(q_cone, "cone_astro").to_pandas()

    rows = []
    for _, r in astro_df.iterrows():
        for name, tra, tdec, dmjd in TARGETS:
            sep = ang_sep_arcsec(r["ra"], r["dec"], tra, tdec)
            if sep <= SEARCH_RADIUS_ARCSEC + 0.01:
                rec = r.to_dict()
                rec.update(target_name=name, target_ra=tra, target_dec=tdec, disc_mjd=dmjd, sep_arcsec=sep)
                rows.append(rec)
    matched_df = pd.DataFrame(rows)
    print(f"  Matched {len(matched_df)} source(s).")

    # --- Task 2: Secondary table joins by source_id IN (...) ---
    sids = sorted(matched_df["source_id"].astype(str).unique().tolist())
    sid_list = ",".join(sids)

    phot_df = run_query(f"""
        SELECT source_id, phot_g_mean_mag, phot_g_mean_flux, phot_g_mean_flux_error,
               phot_g_mean_flux_over_error, phot_g_n_obs, phot_g_n_outlier,
               phot_g_flux_max, phot_g_flux_min, phot_g_flux_median, phot_g_flux_mad,
               phot_g_flux_standard_deviation, phot_g_stetson_index, phot_g_abbe_value,
               phot_g_const_prob, unreliable_g, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp
        FROM gaiadr4.all_source_photometry
        WHERE source_id IN ({sid_list})
    """, "phot").to_pandas()

    flags_df = run_query(f"""
        SELECT source_id, has_epoch_photometry, has_epoch_astrometry, has_epoch_image,
               has_epoch_xp, has_residual_image, phot_variable_flag,
               phot_variable_best_class, phot_variable_score,
               in_galaxy_candidates, in_qso_candidates, non_single_star, sea_env_flag
        FROM gaiadr4.all_source_flags
        WHERE source_id IN ({sid_list})
    """, "flags").to_pandas()

    sa_df = run_query(f"""
        SELECT source_id, name AS alert_name, transit_id AS alert_transit_id
        FROM gaiadr4.science_alerts
        WHERE source_id IN ({sid_list})
    """, "science_alerts").to_pandas()

    mix_df = run_query(f"""
        SELECT alert_source_id, mixed_in_source_id
        FROM gaiadr4.alerts_mixedin_sourceids
        WHERE alert_source_id IN ({sid_list}) OR mixed_in_source_id IN ({sid_list})
    """, "mixedin").to_pandas()

    vari_df = run_query(f"""
        SELECT source_id, classifier_name, classifier_best_class_name,
               classifier_best_class_prob, prob_sn, prob_agn, prob_galaxy,
               prob_cv, prob_microlensing, prob_lpv
        FROM gaiadr4.vari_classifier_result
        WHERE source_id IN ({sid_list}) AND classifier_name = 'Ovr'
    """, "vari").to_pandas()

    sp_df = run_query(f"""
        SELECT source_id, phot_g_corr_ipd, phot_g_corr_exf, phot_g_freq_sde,
               phot_g_freq_fap, phot_g_scanangle_f2, astro_scanangle_f2
        FROM gaiadr4.spurious_signal
        WHERE source_id IN ({sid_list})
    """, "spurious").to_pandas()

    # Secondary check on gaiadr4.gaia_source_environment
    env_or = " OR ".join(
        f"1 = CONTAINS(POINT('ICRS', e.ra, e.dec), CIRCLE('ICRS', {ra}, {dec}, {SEARCH_RADIUS_DEG:.10f}))"
        for _, ra, dec, _ in TARGETS
    )
    env_df = run_query(f"""
        SELECT e.source_id, e.ra, e.dec, e.parent_source_id, e.distance_to_parent_source,
               e.parent_env_flag, e.astrometry_origin, e.phot_g_mean_mag, e.phot_g_n_obs,
               e.matched, e.matched_to_parent
        FROM gaiadr4.gaia_source_environment AS e
        WHERE {env_or}
    """, "env").to_pandas()
    print(f"  gaia_source_environment matches: {len(env_df)}")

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
        merged["alert_name"] = np.nan
        merged["alert_count"] = 0

    # --- Task 3: DataLink EPOCH_PHOTOMETRY (DR4 DATAMODEL_STANDARD) ---
    dl_ids = set(merged.loc[merged["has_epoch_photometry"] == True, "source_id"].astype(str))
    if len(mix_df):
        dl_ids.update(mix_df["alert_source_id"].dropna().astype(str))
        dl_ids.update(mix_df["mixed_in_source_id"].dropna().astype(str))
    dl_ids = sorted(dl_ids)

    print(f"Task 3: Fetching DataLink EPOCH_PHOTOMETRY for {len(dl_ids)} source_id(s)...")
    datalink = Gaia.load_data(
        ids=dl_ids,
        data_release="Gaia DR4",
        data_structure="DATAMODEL_STANDARD",
        retrieval_type="EPOCH_PHOTOMETRY",
        format="votable",
        valid_data=False,
    )

    frames = []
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
            if "source_id" not in df_k.columns:
                df_k["source_id"] = int(sid_str)
            frames.append(df_k)

    epochs = pd.concat(frames, ignore_index=True)
    meta_cols = [
        "source_id", "target_name", "disc_mjd", "sep_arcsec", "in_gaia_source",
        "has_epoch_photometry", "alert_name", "phot_variable_flag",
        "classifier_best_class_name", "prob_sn", "phot_g_corr_ipd",
    ]
    ep = epochs.merge(merged[meta_cols], on="source_id", how="left")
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
        if dt < -60.0 or dt > 450.0:
            return "host_baseline"
        return "intermediate"

    ep["window_class"] = ep["dt_days"].apply(classify_window)

    win_cols = [
        "target_name", "source_id", "sep_arcsec", "disc_mjd", "transit_id",
        "g_obs_time", "g_mjd", "dt_days", "g_n_obs",
        "g_flux", "g_flux_error", "g_flux_over_error", "g_mag",
        "bp_mag", "bp_flux", "bp_flux_error",
        "rp_mag", "rp_flux", "rp_flux_error",
        "transit_acq_flags", "transit_proc_flags",
        "in_gaia_source", "alert_name", "prob_sn", "phot_g_corr_ipd",
    ]
    sn_win_df = ep[ep["window_class"] == "sn_window"].sort_values(["target_name", "sep_arcsec", "dt_days"])
    sn_win_df[win_cols].to_csv("gaia_dr4_sn_window_transits.csv", index=False)

    summary_rows = []
    for _, src in merged.sort_values(["target_name", "sep_arcsec"]).iterrows():
        sid = src["source_id"]
        sub = ep[(ep["source_id"] == sid) & ep["g_flux"].notna() & ep["g_mjd"].notna()]
        sub_win = sub[sub["window_class"] == "sn_window"]
        sub_base = sub[sub["window_class"] == "host_baseline"]

        if len(sub_base) >= 1:
            base_med = float(sub_base["g_flux"].median())
            base_std = float(sub_base["g_flux"].std(ddof=1)) if len(sub_base) >= 2 else np.nan
            base_sigma_mad = float(1.4826 * np.median(np.abs(sub_base["g_flux"] - base_med))) if len(sub_base) >= 2 else np.nan
            base_med_mag = float(sub_base["g_mag"].median()) if sub_base["g_mag"].notna().any() else np.nan
        else:
            base_med = base_std = base_sigma_mad = base_med_mag = np.nan

        if len(sub_win) >= 1:
            pk = sub_win.loc[sub_win["g_flux"].idxmax()]
            peak_mjd, peak_dt = float(pk["g_mjd"]), float(pk["dt_days"])
            peak_flux = float(pk["g_flux"])
            peak_flux_err = float(pk["g_flux_error"]) if pd.notna(pk["g_flux_error"]) else np.nan
            peak_mag = float(pk["g_mag"]) if pd.notna(pk["g_mag"]) else np.nan
        else:
            peak_mjd = peak_dt = peak_flux = peak_flux_err = peak_mag = np.nan

        if pd.notna(peak_flux) and pd.notna(base_med):
            delta_flux = peak_flux - base_med
            terms = [peak_flux_err ** 2] if pd.notna(peak_flux_err) else []
            if pd.notna(base_sigma_mad) and base_sigma_mad > 0:
                terms.append(base_sigma_mad ** 2)
            elif pd.notna(base_std) and base_std > 0:
                terms.append(base_std ** 2)
            comb_err = float(np.sqrt(sum(terms))) if terms else np.nan
            host_sub_snr = float(delta_flux / comb_err) if (pd.notna(comb_err) and comb_err > 0) else np.nan
            epoch_only_snr = float(delta_flux / peak_flux_err) if (pd.notna(peak_flux_err) and peak_flux_err > 0) else np.nan
        else:
            delta_flux = host_sub_snr = epoch_only_snr = np.nan

        if len(sub) >= 1:
            apk = sub.loc[sub["g_flux"].idxmax()]
            all_pk_dt = float(apk["dt_days"])
            all_pk_mag = float(apk["g_mag"]) if pd.notna(apk["g_mag"]) else np.nan
        else:
            all_pk_dt = all_pk_mag = np.nan

        summary_rows.append({
            "target_name": src["target_name"],
            "source_id": sid,
            "sep_arcsec": round(float(src["sep_arcsec"]), 4),
            "disc_mjd": src["disc_mjd"],
            "in_gaia_source": src["in_gaia_source"],
            "has_epoch_photometry": src["has_epoch_photometry"],
            "alert_name": src["alert_name"] if pd.notna(src["alert_name"]) else "",
            "phot_variable_flag": src["phot_variable_flag"],
            "vari_best_class": src["classifier_best_class_name"] if pd.notna(src["classifier_best_class_name"]) else "",
            "prob_sn": round(float(src["prob_sn"]), 6) if pd.notna(src["prob_sn"]) else np.nan,
            "phot_g_mean_mag": round(float(src["phot_g_mean_mag"]), 4) if pd.notna(src["phot_g_mean_mag"]) else np.nan,
            "phot_g_corr_ipd": round(float(src["phot_g_corr_ipd"]), 4) if pd.notna(src["phot_g_corr_ipd"]) else np.nan,
            "ruwe": round(float(src["ruwe"]), 3) if pd.notna(src["ruwe"]) else np.nan,
            "n_g_total": len(sub),
            "n_sn_window": len(sub_win),
            "n_host_baseline": len(sub_base),
            "baseline_median_g_flux": round(base_med, 2) if pd.notna(base_med) else np.nan,
            "baseline_mad_sigma": round(base_sigma_mad, 2) if pd.notna(base_sigma_mad) else np.nan,
            "baseline_median_g_mag": round(base_med_mag, 3) if pd.notna(base_med_mag) else np.nan,
            "sn_peak_mjd": round(peak_mjd, 4) if pd.notna(peak_mjd) else np.nan,
            "sn_peak_dt_days": round(peak_dt, 2) if pd.notna(peak_dt) else np.nan,
            "sn_peak_g_mag": round(peak_mag, 3) if pd.notna(peak_mag) else np.nan,
            "sn_peak_g_flux": round(peak_flux, 2) if pd.notna(peak_flux) else np.nan,
            "sn_peak_g_flux_err": round(peak_flux_err, 2) if pd.notna(peak_flux_err) else np.nan,
            "host_sub_peak_flux": round(delta_flux, 2) if pd.notna(delta_flux) else np.nan,
            "host_sub_peak_snr": round(host_sub_snr, 2) if pd.notna(host_sub_snr) else np.nan,
            "host_sub_snr_epoch_err": round(epoch_only_snr, 2) if pd.notna(epoch_only_snr) else np.nan,
            "mission_peak_dt_days": round(all_pk_dt, 2) if pd.notna(all_pk_dt) else np.nan,
            "mission_peak_g_mag": round(all_pk_mag, 3) if pd.notna(all_pk_mag) else np.nan,
        })

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv("gaia_dr4_sn_detection_summary.csv", index=False)
    print("\nSaved gaia_dr4_sn_window_transits.csv and gaia_dr4_sn_detection_summary.csv")
    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
