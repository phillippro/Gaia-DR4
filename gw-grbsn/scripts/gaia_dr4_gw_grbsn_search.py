#!/usr/bin/env python3
"""
Live ESA Gaia Archive (gaiadr4) search for optical counterparts and baseline
variability diagnostics of:
  (1) O1-O3 Gravitational-Wave (GW) EM / AGN flare candidates (2015-2020)
  (2) Well-known 2014-2020 GRB-associated supernovae (GRB-SNe) / bright GRBs

Methodology:
  - Two-stage ADQL cone search (<= 2.5") on gaiadr4.all_source_astrometry
    followed by WHERE source_id IN (...) joins on science_alerts, vari_summary,
    and all_source_flags (with retry/backoff for ESA archive load shedding).
  - DataLink EPOCH_PHOTOMETRY retrieval (DATA_STRUCTURE=DATAMODEL_STANDARD).
  - DR4 live Vega zero-points verified from data (G=25.623715, BP=25.331338, RP=24.774657).
  - Baseline exclusion window [-120, +450] d around trigger/GW MJD.
  - Shifted off-event null-window SNR tests across the full 2014-2020 baseline.
  - EPOCH_SPECTRUM_XP availability check for >= 5 sigma detected GRB-SNe or
    anomalous AGN flares (skipping mean spectra).
"""

import io
import math
import os
import sys
import time
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests

UA = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)
TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALINK_DATA = "https://gea.esac.esa.int/data-server/data"

# Gaia DR4 Vega zero-points
ZP_G = 25.623715
ZP_BP = 25.331338
ZP_RP = 24.774657
GAIA_OBMT_TO_MJD = 55197.0  # MJD = obmt_day + 2455197.5 - 2400000.5

CONE_RADIUS_ARCSEC = 2.5
CONE_RADIUS_DEG = CONE_RADIUS_ARCSEC / 3600.0
BASE_EXCL_PRE = -120.0
BASE_EXCL_POST = 450.0

OUT_DIR = Path(__file__).resolve().parent
INT_DIR = OUT_DIR.parent / "intermediate"
INT_DIR.mkdir(parents=True, exist_ok=True)


def sexa_to_deg_ra(hms: str) -> float:
    h, m, s = [float(x) for x in hms.split(":")]
    return 15.0 * (h + m / 60.0 + s / 3600.0)


def sexa_to_deg_dec(dms: str) -> float:
    sign = -1.0 if dms.strip().startswith("-") else 1.0
    parts = dms.strip().lstrip("+-").split(":")
    d, m, s = [float(x) for x in parts]
    return sign * (d + m / 60.0 + s / 3600.0)


def angsep_arcsec(ra1, dec1, ra2, dec2):
    """Exact spherical separation in arcseconds (supports numpy arrays)."""
    r1, d1 = np.radians(ra1), np.radians(dec1)
    r2, d2 = np.radians(ra2), np.radians(dec2)
    dra = r2 - r1
    ddec = d2 - d1
    a = np.sin(ddec / 2.0) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(dra / 2.0) ** 2
    return np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))) * 3600.0


def build_target_catalog() -> pd.DataFrame:
    """
    Assemble 20 source-verified targets:
      - GW170817 / AT2017gfo (BNS kilonova, Soares-Santos+2017 / Smartt+2017)
      - 12 Graham et al. (2023) O3 BBH-AGN flare candidates (coordinates &
        peak MJDs from Veronesi et al. 2025, MNRAS 536, 3112, Tables 1-3 & A1;
        exact sexagesimal J-designation positions)
      - 7 well-known 2014-2020 GRB-SNe / bright TeV GRBs (Swift-XRT / UVOT / VLA / TNS)
    """
    rows = [
        # --- GW BNS kilonova ---
        dict(
            target_id="GW170817_AT2017gfo",
            category="GW_KN",
            gw_or_grb="GW170817",
            counterpart="AT2017gfo",
            ra_deg=197.450374,
            dec_deg=-23.381495,
            z=0.0098,
            trigger_mjd=57982.528524,  # 2017-08-17 12:41:04 UT
            peak_mjd=57983.5,
            tg_days=1.0,
            match_type="BNS_KN",
            source_ref="Smartt+2017; Soares-Santos+2017 (NGC 4993)",
        ),
        # --- Graham+2023 O3 BBH-AGN flare candidates (all 8 3D matches + 4 2D matches in 2019) ---
        dict(
            target_id="J124942.30+344928.9",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190521_030229",
            counterpart="ZTF19abanrhr",
            ra_deg=sexa_to_deg_ra("12:49:42.30"),
            dec_deg=sexa_to_deg_dec("+34:49:28.9"),
            z=0.438,
            trigger_mjd=58624.1,
            peak_mjd=58671.0,
            tg_days=16.0,
            match_type="G23_3D",
            source_ref="Graham+2020; Veronesi+2025 MNRAS 536 3112 Table 1/2",
        ),
        dict(
            target_id="J224333.95+760619.2",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190514_065416",
            counterpart="G23_J2243",
            ra_deg=sexa_to_deg_ra("22:43:33.95"),
            dec_deg=sexa_to_deg_dec("+76:06:19.2"),
            z=0.353,
            trigger_mjd=58617.3,
            peak_mjd=58772.0,
            tg_days=11.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J183412.42+365655.2",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190706_222641",
            counterpart="G23_J1834",
            ra_deg=sexa_to_deg_ra("18:34:12.42"),
            dec_deg=sexa_to_deg_dec("+36:56:55.2"),
            z=0.419,
            trigger_mjd=58670.9,
            peak_mjd=58689.0,
            tg_days=13.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J233746.08-013116.3",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190708_232457",
            counterpart="G23_J2337",
            ra_deg=sexa_to_deg_ra("23:37:46.08"),
            dec_deg=sexa_to_deg_dec("-01:31:16.3"),
            z=0.115,
            trigger_mjd=58673.0,
            peak_mjd=58703.0,
            tg_days=8.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J181719.95+541910.0",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190719_215514",
            counterpart="G23_J1817",
            ra_deg=sexa_to_deg_ra("18:17:19.95"),
            dec_deg=sexa_to_deg_dec("+54:19:10.0"),
            z=0.234,
            trigger_mjd=58683.9,
            peak_mjd=58784.0,
            tg_days=17.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J053408.42+085450.7",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190731_140936",
            counterpart="G23_J0534",
            ra_deg=sexa_to_deg_ra("05:34:08.42"),
            dec_deg=sexa_to_deg_dec("+08:54:50.7"),
            z=0.500,
            trigger_mjd=58695.6,
            peak_mjd=58890.0,
            tg_days=17.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J120437.98+500024.0",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190803_022701",
            counterpart="G23_J1204",
            ra_deg=sexa_to_deg_ra("12:04:37.98"),
            dec_deg=sexa_to_deg_dec("+50:00:24.0"),
            z=0.389,
            trigger_mjd=58698.1,
            peak_mjd=58894.0,
            tg_days=17.0,
            match_type="G23_3D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J154342.46+461233.4",
            category="GW_AGN_FLARE",
            gw_or_grb="GW200216_220804",
            counterpart="G23_J1543",
            ra_deg=sexa_to_deg_ra("15:43:42.46"),
            dec_deg=sexa_to_deg_dec("+46:12:33.4"),
            z=0.599,
            trigger_mjd=58895.9,
            peak_mjd=58975.0,
            tg_days=21.0,
            match_type="G23_3D_late",
            source_ref="Graham+2023; Veronesi+2025 Table 1/2",
        ),
        dict(
            target_id="J140941.88+552928.1",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190425_081805",
            counterpart="G23_J1409",
            ra_deg=sexa_to_deg_ra("14:09:41.88"),
            dec_deg=sexa_to_deg_dec("+55:29:28.1"),
            z=0.074,
            trigger_mjd=58598.3,
            peak_mjd=58616.0,
            tg_days=11.0,
            match_type="G23_2D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/3",
        ),
        dict(
            target_id="J152433.35+274311.6",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190425_081805",
            counterpart="G23_J1524",
            ra_deg=sexa_to_deg_ra("15:24:33.35"),
            dec_deg=sexa_to_deg_dec("+27:43:11.6"),
            z=0.069,
            trigger_mjd=58598.3,
            peak_mjd=58611.0,
            tg_days=8.0,
            match_type="G23_2D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/3",
        ),
        dict(
            target_id="J143536.15+173755.4",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190620_030421",
            counterpart="G23_J1435",
            ra_deg=sexa_to_deg_ra("14:35:36.15"),
            dec_deg=sexa_to_deg_dec("+17:37:55.4"),
            z=0.095,
            trigger_mjd=58654.1,
            peak_mjd=58673.0,
            tg_days=9.0,
            match_type="G23_2D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/3",
        ),
        dict(
            target_id="J163641.61+092459.2",
            category="GW_AGN_FLARE",
            gw_or_grb="GW190620_030421",
            counterpart="G23_J1636",
            ra_deg=sexa_to_deg_ra("16:36:41.61"),
            dec_deg=sexa_to_deg_dec("+09:24:59.2"),
            z=1.155,
            trigger_mjd=58654.1,
            peak_mjd=58694.0,
            tg_days=9.0,
            match_type="G23_2D",
            source_ref="Graham+2023; Veronesi+2025 Table 1/3",
        ),
        # --- Well-known 2014-2020 GRB-SNe / bright TeV GRBs ---
        dict(
            target_id="GRB140606B",
            category="GRB_SN",
            gw_or_grb="GRB140606B",
            counterpart="GRB140606B_SN",
            ra_deg=328.12501,
            dec_deg=32.01458,
            z=0.384,
            trigger_mjd=56814.133,  # 2014-06-06 (pre-DR4 nominal start)
            peak_mjd=56834.0,
            tg_days=20.0,
            match_type="GRB_SN_early",
            source_ref="MPE/GROND (mpe.mpg.de/~jcg/grb140606B.html)",
        ),
        dict(
            target_id="GRB150818A",
            category="GRB_SN",
            gw_or_grb="GRB150818A",
            counterpart="GRB150818A_SN",
            ra_deg=230.35616,
            dec_deg=68.34278,
            z=0.282,
            trigger_mjd=57252.48,  # 2015-08-18
            peak_mjd=57268.0,
            tg_days=16.0,
            match_type="GRB_SN",
            source_ref="MPE/GROND (grb150818A.html); Taggart+2020",
        ),
        dict(
            target_id="GRB161219B_SN2016jca",
            category="GRB_SN",
            gw_or_grb="GRB161219B",
            counterpart="SN2016jca",
            ra_deg=sexa_to_deg_ra("06:06:51.428"),
            dec_deg=sexa_to_deg_dec("-26:47:29.52"),
            z=0.1475,
            trigger_mjd=57741.78378,  # 2016-12-19 18:48:39 UT
            peak_mjd=57756.0,
            tg_days=14.0,
            match_type="GRB_SN",
            source_ref="VLA GCN 20313; UVOT GCN 20306; Cano+2017",
        ),
        dict(
            target_id="GRB171010A_SN2017htp",
            category="GRB_SN",
            gw_or_grb="GRB171010A",
            counterpart="SN2017htp",
            ra_deg=sexa_to_deg_ra("04:26:19.46"),
            dec_deg=sexa_to_deg_dec("-10:27:45.9"),
            z=0.33,
            trigger_mjd=58036.79225,  # 2017-10-10 19:00:50.58 UT
            peak_mjd=58057.0,
            tg_days=20.0,
            match_type="GRB_SN",
            source_ref="Fermi GCN 21992; Melandri+2019 MNRAS 490 5366",
        ),
        dict(
            target_id="GRB171205A_SN2017iuk",
            category="GRB_SN",
            gw_or_grb="GRB171205A",
            counterpart="SN2017iuk",
            ra_deg=sexa_to_deg_ra("11:09:39.547"),
            dec_deg=sexa_to_deg_dec("-12:35:18.0"),
            z=0.0368,
            trigger_mjd=58092.30606,  # 2017-12-05 07:20:43.9 UT
            peak_mjd=58105.0,
            tg_days=13.0,
            match_type="GRB_SN",
            source_ref="TNS 2017iuk; Izzo+2019; D'Elia+2018",
        ),
        dict(
            target_id="GRB180728A_SN2018fip",
            category="GRB_SN",
            gw_or_grb="GRB180728A",
            counterpart="SN2018fip",
            ra_deg=sexa_to_deg_ra("16:54:15.61"),
            dec_deg=sexa_to_deg_dec("-54:02:39.6"),
            z=0.117,
            trigger_mjd=58327.72891,  # 2018-07-28 17:29:38 UT
            peak_mjd=58342.0,
            tg_days=14.0,
            match_type="GRB_SN",
            source_ref="Swift-XRT enhanced; TNS 2018fip; Izzo+2018",
        ),
        dict(
            target_id="GRB190114C",
            category="GRB_TEV",
            gw_or_grb="GRB190114C",
            counterpart="GRB190114C_OT",
            ra_deg=54.50500,
            dec_deg=-26.94600,
            z=0.4245,
            trigger_mjd=58497.87295,  # 2019-01-14 20:57:03 UT
            peak_mjd=58497.9,
            tg_days=1.0,
            match_type="GRB_TeV",
            source_ref="Swift/MAGIC; GCN 23688/23695",
        ),
        dict(
            target_id="GRB190829A_SN2019oyw",
            category="GRB_SN",
            gw_or_grb="GRB190829A",
            counterpart="SN2019oyw",
            ra_deg=sexa_to_deg_ra("02:58:10.50"),
            dec_deg=sexa_to_deg_dec("-08:57:29.8"),
            z=0.0785,
            trigger_mjd=58724.83047,  # 2019-08-29 19:55:53 UT
            peak_mjd=58742.0,
            tg_days=17.0,
            match_type="GRB_SN_TeV",
            source_ref="Swift-XRT enhanced; H.E.S.S.; Hu+2021",
        ),
    ]
    return pd.DataFrame(rows)


def tap_query_csv(adql: str, retries: int = 10, timeout: int = 35) -> pd.DataFrame:
    """Execute ADQL sync query on ESA Gaia Archive with retry/backoff."""
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(
                TAP_SYNC,
                params={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "QUERY": adql,
                },
                headers={"User-Agent": UA},
                timeout=timeout,
            )
            if r.status_code == 200:
                txt = r.text.strip()
                if not txt:
                    return pd.DataFrame()
                return pd.read_csv(io.StringIO(txt))
            if r.status_code in (429, 500, 502, 503, 504):
                last_err = f"HTTP {r.status_code}"
                time.sleep(min(2.0 * attempt, 12.0))
                continue
            raise RuntimeError(f"HTTP {r.status_code}: {r.text[:300]}")
        except Exception as e:
            last_err = str(e)
            time.sleep(min(2.0 * attempt, 12.0))
    raise RuntimeError(f"TAP query failed after {retries} retries: {last_err}")


def fetch_epoch_photometry(source_id: int, retries: int = 8, timeout: int = 40) -> pd.DataFrame:
    """Fetch Gaia DR4 DataLink EPOCH_PHOTOMETRY in DATAMODEL_STANDARD CSV format."""
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(
                DATALINK_DATA,
                params={
                    "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                    "DATA_RELEASE": "Gaia DR4",
                    "ID": f"Gaia DR4 {source_id}",
                    "DATA_STRUCTURE": "DATAMODEL_STANDARD",
                    "FORMAT": "csv",
                },
                headers={"User-Agent": UA},
                timeout=timeout,
            )
            if r.status_code == 200:
                txt = r.text.strip()
                if not txt or "source_id" not in txt.splitlines()[0]:
                    return pd.DataFrame()
                return pd.read_csv(io.StringIO(txt))
            if r.status_code == 404:
                return pd.DataFrame()
            if r.status_code in (429, 500, 502, 503, 504):
                last_err = f"HTTP {r.status_code}"
                time.sleep(min(2.5 * attempt, 14.0))
                continue
            last_err = f"HTTP {r.status_code}: {r.text[:200]}"
            time.sleep(2.0)
        except Exception as e:
            last_err = str(e)
            time.sleep(min(2.5 * attempt, 14.0))
    print(f"    [WARN] EPOCH_PHOTOMETRY failed for {source_id}: {last_err}")
    return pd.DataFrame()


def check_epoch_xp(source_id: int, retries: int = 3, timeout: int = 30) -> Tuple[bool, int]:
    """Check if EPOCH_SPECTRUM_XP exists for source_id without downloading mean spectra."""
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(
                DATALINK_DATA,
                params={
                    "RETRIEVAL_TYPE": "EPOCH_SPECTRUM_XP",
                    "DATA_RELEASE": "Gaia DR4",
                    "ID": f"Gaia DR4 {source_id}",
                    "DATA_STRUCTURE": "DATAMODEL_STANDARD",
                    "FORMAT": "csv",
                },
                headers={"User-Agent": UA},
                timeout=timeout,
                stream=True,
            )
            status = r.status_code
            chunk = next(r.iter_content(chunk_size=1024), b"").decode("utf-8", errors="ignore")
            r.close()
            if status == 200 and len(chunk) > 50 and "source_id" in chunk.splitlines()[0]:
                return True, 1
            if status in (404, 204):
                return False, 0
            if status == 200 and len(chunk) < 50:
                return False, 0
            time.sleep(2.0 * attempt)
        except Exception:
            time.sleep(2.0 * attempt)
    return False, 0


def robust_sigma(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    return float(1.4826 * mad)


def flux_to_mag(flux: float, zp: float) -> float:
    if flux is None or not np.isfinite(flux) or flux <= 0:
        return np.nan
    return float(zp - 2.5 * np.log10(flux))


def analyze_source(
    target: dict,
    src_row: dict,
    ep: pd.DataFrame,
    alert_names: List[str],
    vari_row: Optional[dict],
) -> Tuple[dict, List[dict], List[dict]]:
    """Compute host-subtracted peak, SNR, BP-RP, and shifted off-event null controls."""
    sid = int(src_row["source_id"])
    t0 = float(target["trigger_mjd"])
    t_peak_lit = float(target["peak_mjd"])
    cat = target["category"]

    # Clean G-band epochs
    ep = ep.copy()
    ep["mjd"] = pd.to_numeric(ep["g_obs_time"], errors="coerce") + GAIA_OBMT_TO_MJD
    ep["dt_days"] = ep["mjd"] - t0
    ep["g_flux_num"] = pd.to_numeric(ep["g_flux"], errors="coerce")
    ep["g_err_num"] = pd.to_numeric(ep["g_flux_error"], errors="coerce")
    ep["g_mag_zp"] = ep["g_flux_num"].apply(lambda f: flux_to_mag(f, ZP_G))
    ep["bp_flux_num"] = pd.to_numeric(ep["bp_flux"], errors="coerce")
    ep["bp_err_num"] = pd.to_numeric(ep["bp_flux_error"], errors="coerce")
    ep["rp_flux_num"] = pd.to_numeric(ep["rp_flux"], errors="coerce")
    ep["rp_err_num"] = pd.to_numeric(ep["rp_flux_error"], errors="coerce")

    good = ep[np.isfinite(ep["mjd"]) & np.isfinite(ep["g_flux_num"]) & np.isfinite(ep["g_err_num"])].copy()
    good = good.sort_values("mjd").reset_index(drop=True)

    # Zero-point verification against DR4 archive g_mag
    zp_diffs = []
    if "g_mag" in good.columns:
        gm_arch = pd.to_numeric(good["g_mag"], errors="coerce")
        valid_zp = np.isfinite(gm_arch) & (good["g_flux_num"] > 0)
        if valid_zp.any():
            zp_live = gm_arch[valid_zp] + 2.5 * np.log10(good["g_flux_num"][valid_zp])
            zp_diffs = (zp_live - ZP_G).dropna().values

    # Baseline: outside [-120, +450] d around trigger MJD
    base_mask = (good["dt_days"] < BASE_EXCL_PRE) | (good["dt_days"] > BASE_EXCL_POST)
    base_df = good[base_mask]
    # Fallback: if < 5 baseline epochs, use all pre-trigger < -20 d
    if len(base_df) < 5:
        base_df = good[good["dt_days"] < -20.0]

    n_base = len(base_df)
    if n_base >= 3:
        base_flux_med = float(np.median(base_df["g_flux_num"]))
        base_flux_mad = robust_sigma(base_df["g_flux_num"].values)
        base_err_med = float(np.median(base_df["g_err_num"]))
        base_sigma = float(max(base_flux_mad, base_err_med))
        base_g_mag = flux_to_mag(base_flux_med, ZP_G)
    elif n_base >= 1:
        base_flux_med = float(np.median(base_df["g_flux_num"]))
        base_flux_mad = np.nan
        base_err_med = float(np.median(base_df["g_err_num"]))
        base_sigma = base_err_med
        base_g_mag = flux_to_mag(base_flux_med, ZP_G)
    else:
        base_flux_med = 0.0
        base_flux_mad = np.nan
        base_err_med = np.nan
        base_sigma = np.nan
        base_g_mag = np.nan

    # BP & RP baseline medians
    bp_base = base_df["bp_flux_num"].dropna()
    rp_base = base_df["rp_flux_num"].dropna()
    bp_base_med = float(np.median(bp_base)) if len(bp_base) >= 3 else (float(np.median(bp_base)) if len(bp_base) >= 1 else np.nan)
    rp_base_med = float(np.median(rp_base)) if len(rp_base) >= 3 else (float(np.median(rp_base)) if len(rp_base) >= 1 else np.nan)

    # Event window definition
    if cat == "GW_AGN_FLARE":
        win_start, win_end = 0.0, 220.0
        win_half = 45.0  # narrow flare window around reported peak_mjd
    elif cat == "GW_KN":
        win_start, win_end = -1.0, 30.0
        win_half = 15.0
    else:
        win_start, win_end = -1.0, 120.0
        win_half = 60.0

    evt_df = good[(good["dt_days"] >= win_start) & (good["dt_days"] <= win_end)].copy()
    pre_df = good[(good["dt_days"] >= -30.0) & (good["dt_days"] < 0.0)].copy()

    # Compute per-transit excess SNR relative to baseline (using combined err & robust scatter)
    def calc_snr(df_sub):
        if len(df_sub) == 0 or not np.isfinite(base_flux_med):
            return np.array([]), np.array([])
        dfx = df_sub["g_flux_num"].values - base_flux_med
        eff_err = np.sqrt(df_sub["g_err_num"].values ** 2 + (base_flux_mad ** 2 if np.isfinite(base_flux_mad) else 0.0))
        eff_err = np.where(np.isfinite(eff_err) & (eff_err > 0), eff_err, np.nan)
        snr = dfx / eff_err
        return dfx, snr

    all_dfx, all_snr = calc_snr(good)
    good["dg_flux"] = all_dfx
    good["snr_vs_base"] = all_snr

    # Peak in event window
    peak_dt = np.nan
    peak_mjd = np.nan
    peak_dfx = np.nan
    peak_snr = np.nan
    peak_snr_stat = np.nan
    peak_g_sub = np.nan
    peak_bprp_sub = np.nan
    peak_g_total = np.nan
    n_evt_ge3 = 0
    n_evt_ge5 = 0

    if len(evt_df) > 0:
        evt_df = good[(good["dt_days"] >= win_start) & (good["dt_days"] <= win_end)].copy()
        if np.isfinite(evt_df["snr_vs_base"]).any():
            idx = int(evt_df["snr_vs_base"].idxmax())
            pk = evt_df.loc[idx]
            peak_dt = float(pk["dt_days"])
            peak_mjd = float(pk["mjd"])
            peak_dfx = float(pk["dg_flux"])
            peak_snr = float(pk["snr_vs_base"])
            peak_snr_stat = float(peak_dfx / pk["g_err_num"]) if pk["g_err_num"] > 0 else np.nan
            peak_g_total = float(pk["g_mag_zp"])
            peak_g_sub = flux_to_mag(peak_dfx, ZP_G)
            if np.isfinite(pk["bp_flux_num"]) and np.isfinite(pk["rp_flux_num"]) and np.isfinite(bp_base_med) and np.isfinite(rp_base_med):
                dbp = float(pk["bp_flux_num"] - bp_base_med)
                drp = float(pk["rp_flux_num"] - rp_base_med)
                if dbp > 0 and drp > 0:
                    peak_bprp_sub = flux_to_mag(dbp, ZP_BP) - flux_to_mag(drp, ZP_RP)
            n_evt_ge3 = int((evt_df["snr_vs_base"] >= 3.0).sum())
            n_evt_ge5 = int((evt_df["snr_vs_base"] >= 5.0).sum())

    # Narrow flare peak window for AGN (within +/- 45d of reported ZTF peak MJD)
    flare_n_obs = 0
    flare_peak_snr = np.nan
    flare_peak_dt_from_lit = np.nan
    if cat == "GW_AGN_FLARE":
        fl_df = good[(good["mjd"] >= t_peak_lit - win_half) & (good["mjd"] <= t_peak_lit + win_half)]
        flare_n_obs = len(fl_df)
        if flare_n_obs > 0 and np.isfinite(fl_df["snr_vs_base"]).any():
            pkf = fl_df.loc[int(fl_df["snr_vs_base"].idxmax())]
            flare_peak_snr = float(pkf["snr_vs_base"])
            flare_peak_dt_from_lit = float(pkf["mjd"] - t_peak_lit)

    # Shifted off-event null-window controls across the full 2014-2020 baseline
    null_rows = []
    null_max_snrs = []
    null_window_width = 90.0 if cat == "GW_AGN_FLARE" else 120.0
    if len(base_df) >= 5:
        b_min, b_max = float(base_df["mjd"].min()), float(base_df["mjd"].max())
        step = 60.0
        centers = np.arange(b_min + null_window_width / 2.0, b_max - null_window_width / 2.0 + 1.0, step)
        for c in centers:
            # Skip any window overlapping [-120, +450] around trigger
            if (c + null_window_width / 2.0 >= t0 + BASE_EXCL_PRE) and (c - null_window_width / 2.0 <= t0 + BASE_EXCL_POST):
                continue
            w = good[(good["mjd"] >= c - null_window_width / 2.0) & (good["mjd"] <= c + null_window_width / 2.0)]
            if len(w) == 0 or not np.isfinite(w["snr_vs_base"]).any():
                continue
            w_max_snr = float(w["snr_vs_base"].max())
            w_min_snr = float(w["snr_vs_base"].min())
            null_max_snrs.append(w_max_snr)
            null_rows.append(
                dict(
                    target_id=target["target_id"],
                    category=cat,
                    source_id=str(sid),
                    window_center_mjd=round(float(c), 2),
                    dt_center_days=round(float(c - t0), 1),
                    window_width_days=null_window_width,
                    n_transits=len(w),
                    max_snr_vs_base=round(w_max_snr, 3),
                    min_snr_vs_base=round(w_min_snr, 3),
                    max_dg_flux=round(float(w["dg_flux"].max()), 3),
                )
            )

    null_n = len(null_max_snrs)
    null_max = float(np.max(null_max_snrs)) if null_n > 0 else np.nan
    null_med = float(np.median(null_max_snrs)) if null_n > 0 else np.nan
    null_p95 = float(np.percentile(null_max_snrs, 95)) if null_n > 0 else np.nan
    test_snr = flare_peak_snr if (cat == "GW_AGN_FLARE" and np.isfinite(flare_peak_snr)) else peak_snr
    if null_n > 0 and np.isfinite(test_snr):
        n_ge = sum(1 for x in null_max_snrs if x >= test_snr)
        p_emp = float((n_ge + 1) / (null_n + 1))
        null_frac_exceed = float(n_ge / null_n)
    else:
        p_emp = np.nan
        null_frac_exceed = np.nan

    # Full light curve range
    lc_min_mjd = float(good["mjd"].min()) if len(good) else np.nan
    lc_max_mjd = float(good["mjd"].max()) if len(good) else np.nan
    # Closest transit to trigger
    if len(good):
        cl_idx = int((good["dt_days"].abs()).idxmin())
        closest_dt = float(good.loc[cl_idx, "dt_days"])
    else:
        closest_dt = np.nan

    # Check vari_summary flags
    in_vari_agn = bool(vari_row["in_vari_agn"]) if (vari_row and "in_vari_agn" in vari_row and pd.notna(vari_row["in_vari_agn"])) else False
    vari_std_over_err = float(vari_row["std_dev_over_rms_err_mag_g_fov"]) if (vari_row and "std_dev_over_rms_err_mag_g_fov" in vari_row and pd.notna(vari_row["std_dev_over_rms_err_mag_g_fov"])) else np.nan

    # Per-transit rows to save
    transit_rows = []
    for _, row in good.iterrows():
        transit_rows.append(
            dict(
                target_id=target["target_id"],
                category=cat,
                source_id=str(sid),
                transit_id=str(row["transit_id"]),
                mjd=round(float(row["mjd"]), 5),
                dt_days=round(float(row["dt_days"]), 4),
                in_baseline=bool((row["dt_days"] < BASE_EXCL_PRE) or (row["dt_days"] > BASE_EXCL_POST)),
                in_event_window=bool((row["dt_days"] >= win_start) and (row["dt_days"] <= win_end)),
                g_flux=round(float(row["g_flux_num"]), 4),
                g_flux_error=round(float(row["g_err_num"]), 4),
                g_mag_vega=round(float(row["g_mag_zp"]), 4) if np.isfinite(row["g_mag_zp"]) else np.nan,
                dg_flux=round(float(row["dg_flux"]), 4) if np.isfinite(row["dg_flux"]) else np.nan,
                snr_vs_base=round(float(row["snr_vs_base"]), 3) if np.isfinite(row["snr_vs_base"]) else np.nan,
                bp_flux=round(float(row["bp_flux_num"]), 4) if np.isfinite(row["bp_flux_num"]) else np.nan,
                bp_flux_error=round(float(row["bp_err_num"]), 4) if np.isfinite(row["bp_err_num"]) else np.nan,
                rp_flux=round(float(row["rp_flux_num"]), 4) if np.isfinite(row["rp_flux_num"]) else np.nan,
                rp_flux_error=round(float(row["rp_err_num"]), 4) if np.isfinite(row["rp_err_num"]) else np.nan,
            )
        )

    summary = dict(
        target_id=target["target_id"],
        category=cat,
        gw_or_grb=target["gw_or_grb"],
        counterpart=target["counterpart"],
        match_type=target["match_type"],
        z=target["z"],
        trigger_mjd=target["trigger_mjd"],
        peak_mjd_lit=target["peak_mjd"],
        gaia_source_id=str(sid),
        sep_arcsec=round(float(src_row["sep_arcsec"]), 4),
        raw_g_mean_mag=round(float(src_row["raw_g_mean_mag"]), 3) if pd.notna(src_row.get("raw_g_mean_mag")) else np.nan,
        in_gaia_source=bool(src_row.get("in_gaia_source", False)),
        ruwe=round(float(src_row["ruwe"]), 3) if pd.notna(src_row.get("ruwe")) else np.nan,
        science_alert_names=";".join(alert_names) if alert_names else "",
        in_vari_agn=in_vari_agn,
        vari_std_over_err_g=round(vari_std_over_err, 2) if np.isfinite(vari_std_over_err) else np.nan,
        n_transits_total=len(good),
        n_base_transits=n_base,
        n_pre30_transits=len(pre_df),
        n_event_transits=len(evt_df),
        n_flare_pm45_transits=flare_n_obs,
        lc_min_mjd=round(lc_min_mjd, 2) if np.isfinite(lc_min_mjd) else np.nan,
        lc_max_mjd=round(lc_max_mjd, 2) if np.isfinite(lc_max_mjd) else np.nan,
        closest_dt_days=round(closest_dt, 2) if np.isfinite(closest_dt) else np.nan,
        base_flux_med=round(base_flux_med, 3) if np.isfinite(base_flux_med) else np.nan,
        base_flux_mad_sigma=round(base_flux_mad, 3) if np.isfinite(base_flux_mad) else np.nan,
        base_err_med=round(base_err_med, 3) if np.isfinite(base_err_med) else np.nan,
        base_g_mag=round(base_g_mag, 3) if np.isfinite(base_g_mag) else np.nan,
        peak_dt_days=round(peak_dt, 2) if np.isfinite(peak_dt) else np.nan,
        peak_mjd_obs=round(peak_mjd, 2) if np.isfinite(peak_mjd) else np.nan,
        peak_g_total_mag=round(peak_g_total, 3) if np.isfinite(peak_g_total) else np.nan,
        peak_dg_flux=round(peak_dfx, 3) if np.isfinite(peak_dfx) else np.nan,
        peak_g_sub_mag=round(peak_g_sub, 3) if np.isfinite(peak_g_sub) else np.nan,
        peak_bprp_sub_mag=round(peak_bprp_sub, 3) if np.isfinite(peak_bprp_sub) else np.nan,
        peak_snr_vs_base=round(peak_snr, 2) if np.isfinite(peak_snr) else np.nan,
        peak_snr_stat_only=round(peak_snr_stat, 2) if np.isfinite(peak_snr_stat) else np.nan,
        flare_pm45_peak_snr=round(flare_peak_snr, 2) if np.isfinite(flare_peak_snr) else np.nan,
        flare_pm45_dt_lit_days=round(flare_peak_dt_from_lit, 2) if np.isfinite(flare_peak_dt_from_lit) else np.nan,
        n_evt_ge3sigma=n_evt_ge3,
        n_evt_ge5sigma=n_evt_ge5,
        null_n_windows=null_n,
        null_med_max_snr=round(null_med, 2) if np.isfinite(null_med) else np.nan,
        null_p95_max_snr=round(null_p95, 2) if np.isfinite(null_p95) else np.nan,
        null_global_max_snr=round(null_max, 2) if np.isfinite(null_max) else np.nan,
        null_frac_exceed=round(null_frac_exceed, 3) if np.isfinite(null_frac_exceed) else np.nan,
        p_emp_vs_baseline=round(p_emp, 4) if np.isfinite(p_emp) else np.nan,
        has_epoch_xp=False,
        zp_g_max_abs_diff=round(float(np.max(np.abs(zp_diffs))), 6) if len(zp_diffs) else np.nan,
    )
    return summary, null_rows, transit_rows


def main():
    targets = build_target_catalog()
    targets_csv = OUT_DIR / "gw_grbsn_2014_2020.csv"
    targets.to_csv(targets_csv, index=False)
    print(f"Saved {len(targets)} verified targets -> {targets_csv}")

    # Stage 1: Cone search (<= 2.5") on gaiadr4.all_source_astrometry
    print(f"\n[Stage 1] Two-stage ADQL cone search (r <= {CONE_RADIUS_ARCSEC}\") on gaiadr4.all_source_astrometry...")
    all_matches = []
    for _, t in targets.iterrows():
        ra, dec = float(t["ra_deg"]), float(t["dec_deg"])
        adql = (
            "SELECT source_id, ra, dec, ruwe, in_gaia_source, raw_g_mean_mag, matched_transits, duplicated_source "
            "FROM gaiadr4.all_source_astrometry "
            f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {CONE_RADIUS_DEG:.8f}))"
        )
        df = tap_query_csv(adql)
        if len(df) > 0:
            df["sep_arcsec"] = angsep_arcsec(ra, dec, df["ra"].values, df["dec"].values)
            df = df.sort_values("sep_arcsec").reset_index(drop=True)
            df["target_id"] = t["target_id"]
            all_matches.append(df)
            s = df.iloc[0]
            print(f"  MATCH {t['target_id']:24s} -> {len(df)} src(s); nearest={int(s['source_id'])} sep={s['sep_arcsec']:.3f}\" G~{s['raw_g_mean_mag']}")
        else:
            print(f"  NONE  {t['target_id']:24s}")
        time.sleep(0.35)

    if not all_matches:
        print("No Gaia DR4 matches found!")
        return

    match_df = pd.concat(all_matches, ignore_index=True)
    # Keep nearest match per target (and also log all in intermediate)
    match_df.to_csv(INT_DIR / "gaia_dr4_all_cone_matches.csv", index=False)
    nearest_df = match_df.sort_values("sep_arcsec").groupby("target_id", as_index=False).first()
    matched_sids = sorted({int(x) for x in nearest_df["source_id"].unique()})
    sid_list_sql = ",".join(str(s) for s in matched_sids)
    print(f"\n[Stage 2] Joining {len(matched_sids)} unique nearest source_ids against science_alerts & vari_summary...")

    # Join science_alerts
    alerts_df = tap_query_csv(f"SELECT source_id, transit_id, name FROM gaiadr4.science_alerts WHERE source_id IN ({sid_list_sql})")
    alerts_map: Dict[int, List[str]] = {}
    if len(alerts_df) > 0:
        for sid_val, grp in alerts_df.groupby("source_id"):
            alerts_map[int(sid_val)] = sorted(set(grp["name"].dropna().astype(str).tolist()))
    print(f"  science_alerts matches: {len(alerts_map)} source(s) -> {alerts_map}")

    # Join vari_summary
    vari_df = tap_query_csv(
        "SELECT source_id, num_selected_g_fov, range_mag_g_fov, std_dev_mag_g_fov, "
        "std_dev_over_rms_err_mag_g_fov, in_vari_agn, in_vari_short_timescale, in_vari_microlensing "
        f"FROM gaiadr4.vari_summary WHERE source_id IN ({sid_list_sql})"
    )
    vari_map: Dict[int, dict] = {}
    if len(vari_df) > 0:
        for _, vr in vari_df.iterrows():
            vari_map[int(vr["source_id"])] = vr.to_dict()
    print(f"  vari_summary matches: {len(vari_map)} source(s)")

    # Stage 3: Fetch DataLink EPOCH_PHOTOMETRY & analyze
    print(f"\n[Stage 3] Fetching EPOCH_PHOTOMETRY (DATAMODEL_STANDARD) for {len(nearest_df)} matched targets...")
    summaries = []
    all_null_rows = []
    all_transit_rows = []

    match_by_target = {r["target_id"]: r for _, r in nearest_df.iterrows()}

    for _, t in targets.iterrows():
        tid = t["target_id"]
        if tid not in match_by_target:
            summaries.append(
                dict(
                    target_id=tid,
                    category=t["category"],
                    gw_or_grb=t["gw_or_grb"],
                    counterpart=t["counterpart"],
                    match_type=t["match_type"],
                    z=t["z"],
                    trigger_mjd=t["trigger_mjd"],
                    peak_mjd_lit=t["peak_mjd"],
                    gaia_source_id="",
                    sep_arcsec=np.nan,
                    raw_g_mean_mag=np.nan,
                    in_gaia_source=False,
                    ruwe=np.nan,
                    science_alert_names="",
                    in_vari_agn=False,
                    vari_std_over_err_g=np.nan,
                    n_transits_total=0,
                    n_base_transits=0,
                    n_pre30_transits=0,
                    n_event_transits=0,
                    n_flare_pm45_transits=0,
                    lc_min_mjd=np.nan,
                    lc_max_mjd=np.nan,
                    closest_dt_days=np.nan,
                    base_flux_med=np.nan,
                    base_flux_mad_sigma=np.nan,
                    base_err_med=np.nan,
                    base_g_mag=np.nan,
                    peak_dt_days=np.nan,
                    peak_mjd_obs=np.nan,
                    peak_g_total_mag=np.nan,
                    peak_dg_flux=np.nan,
                    peak_g_sub_mag=np.nan,
                    peak_bprp_sub_mag=np.nan,
                    peak_snr_vs_base=np.nan,
                    peak_snr_stat_only=np.nan,
                    flare_pm45_peak_snr=np.nan,
                    flare_pm45_dt_lit_days=np.nan,
                    n_evt_ge3sigma=0,
                    n_evt_ge5sigma=0,
                    null_n_windows=0,
                    null_med_max_snr=np.nan,
                    null_p95_max_snr=np.nan,
                    null_global_max_snr=np.nan,
                    null_frac_exceed=np.nan,
                    p_emp_vs_baseline=np.nan,
                    has_epoch_xp=False,
                    zp_g_max_abs_diff=np.nan,
                )
            )
            continue

        srow = match_by_target[tid]
        sid = int(srow["source_id"])
        ep = fetch_epoch_photometry(sid)
        if len(ep) == 0:
            print(f"  EMPTY_EP {tid:24s} sid={sid}")
            summaries.append(
                dict(
                    target_id=tid,
                    category=t["category"],
                    gw_or_grb=t["gw_or_grb"],
                    counterpart=t["counterpart"],
                    match_type=t["match_type"],
                    z=t["z"],
                    trigger_mjd=t["trigger_mjd"],
                    peak_mjd_lit=t["peak_mjd"],
                    gaia_source_id=str(sid),
                    sep_arcsec=round(float(srow["sep_arcsec"]), 4),
                    raw_g_mean_mag=round(float(srow["raw_g_mean_mag"]), 3) if pd.notna(srow.get("raw_g_mean_mag")) else np.nan,
                    in_gaia_source=bool(srow.get("in_gaia_source", False)),
                    ruwe=round(float(srow["ruwe"]), 3) if pd.notna(srow.get("ruwe")) else np.nan,
                    science_alert_names=";".join(alerts_map.get(sid, [])),
                    in_vari_agn=bool(vari_map.get(sid, {}).get("in_vari_agn", False)),
                    vari_std_over_err_g=np.nan,
                    n_transits_total=0,
                    n_base_transits=0,
                    n_pre30_transits=0,
                    n_event_transits=0,
                    n_flare_pm45_transits=0,
                    lc_min_mjd=np.nan,
                    lc_max_mjd=np.nan,
                    closest_dt_days=np.nan,
                    base_flux_med=np.nan,
                    base_flux_mad_sigma=np.nan,
                    base_err_med=np.nan,
                    base_g_mag=np.nan,
                    peak_dt_days=np.nan,
                    peak_mjd_obs=np.nan,
                    peak_g_total_mag=np.nan,
                    peak_dg_flux=np.nan,
                    peak_g_sub_mag=np.nan,
                    peak_bprp_sub_mag=np.nan,
                    peak_snr_vs_base=np.nan,
                    peak_snr_stat_only=np.nan,
                    flare_pm45_peak_snr=np.nan,
                    flare_pm45_dt_lit_days=np.nan,
                    n_evt_ge3sigma=0,
                    n_evt_ge5sigma=0,
                    null_n_windows=0,
                    null_med_max_snr=np.nan,
                    null_p95_max_snr=np.nan,
                    null_global_max_snr=np.nan,
                    null_frac_exceed=np.nan,
                    p_emp_vs_baseline=np.nan,
                    has_epoch_xp=False,
                    zp_g_max_abs_diff=np.nan,
                )
            )
            continue

        summ, nrows, trows = analyze_source(t.to_dict(), srow.to_dict(), ep, alerts_map.get(sid, []), vari_map.get(sid))

        # Stage 4: Check EPOCH_SPECTRUM_XP for strong (>=5σ) detections or bright GRB-SNe / anomalous AGNs
        if (summ["peak_snr_vs_base"] >= 5.0) or (summ["flare_pm45_peak_snr"] >= 5.0) or (t["category"].startswith("GRB") and summ["n_evt_ge3sigma"] >= 1):
            has_xp, _ = check_epoch_xp(sid)
            summ["has_epoch_xp"] = has_xp

        summaries.append(summ)
        all_null_rows.extend(nrows)
        all_transit_rows.extend(trows)
        print(
            f"  OK {tid:24s} N={summ['n_transits_total']:3d} base={summ['n_base_transits']:3d} "
            f"evt={summ['n_event_transits']:2d} pkSNR={summ['peak_snr_vs_base']:6.2f} "
            f"flSNR={summ['flare_pm45_peak_snr']:6.2f} nullMax={summ['null_global_max_snr']:6.2f} "
            f"p_emp={summ['p_emp_vs_baseline']} alert={summ['science_alert_names'] or '-'}"
        )
        time.sleep(0.35)

    sum_df = pd.DataFrame(summaries)
    null_df = pd.DataFrame(all_null_rows)
    tr_df = pd.DataFrame(all_transit_rows)

    sum_df.to_csv(OUT_DIR / "gaia_dr4_gw_grbsn_summary.csv", index=False)
    null_df.to_csv(OUT_DIR / "gaia_dr4_gw_grbsn_null_controls.csv", index=False)
    tr_df.to_csv(OUT_DIR / "gaia_dr4_gw_grbsn_transits.csv", index=False)

    print(f"\nSaved deliverables to {OUT_DIR}:")
    print(f"  gw_grbsn_2014_2020.csv              ({len(targets)} rows)")
    print(f"  gaia_dr4_gw_grbsn_summary.csv       ({len(sum_df)} rows)")
    print(f"  gaia_dr4_gw_grbsn_null_controls.csv ({len(null_df)} rows)")
    print(f"  gaia_dr4_gw_grbsn_transits.csv      ({len(tr_df)} rows)")


if __name__ == "__main__":
    main()
