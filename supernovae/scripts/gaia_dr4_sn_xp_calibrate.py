#!/usr/bin/env python3
"""
Gaia DR4 Epoch BP/RP Spectrum Wavelength Mapping & Calibration Wrapper
======================================================================
Uses GaiaXPy 3.0.0's official DR4 bundled dispersion function
(`TabulatedDispersionFunction-DR4-v461zv198u.csv`) and basic DR4 BP/RP
response curves (`bp_dr4_v461z-q15_response.npz`, `rp_dr4_v198u-q18_response.npz`)
to map cached `EPOCH_SPECTRUM_XP` host-subtracted difference spectra onto
physical wavelength (nm).

Calibration Mode Honesty:
- GaiaXPy 3.0.0 supports DR4 epoch-spectrum forward modeling via
  `gaiaxpy.xp_epoch_spectra.load_calibration_libraries(...)`, which requires
  downloading the external ~2 GB ESA DR4 PhotPipe calibration library.
- When `--photpipe-lib` is NOT provided, this script runs in
  **`DR4_DISPERSION_MAPPED_RELATIVE`** mode: exact official DR4 pseudo-wavelength
  -> physical wavelength (nm) mapping + instrument-response weighting for
  relative SED diagnostics. It does NOT fabricate PhotPipe absolute fluxes.
- Supply `--photpipe-lib /path/to/dr4_photpipe_lib` in a local environment to
  enable full `gaiaxpy.xp_epoch_spectra` PhotPipe forward-modeling.
"""

from __future__ import annotations

import argparse
import os
import pickle
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

try:
    import gaiaxpy
    GAIAXPY_VERSION = getattr(gaiaxpy, "__version__", "installed")
    GAIAXPY_ROOT = Path(gaiaxpy.__file__).resolve().parent
except ImportError:
    gaiaxpy = None
    GAIAXPY_VERSION = None
    GAIAXPY_ROOT = None

# Default project paths
SCRIPT_DIR = Path(__file__).resolve().parent
BASE_DIR = SCRIPT_DIR.parent
INTERMEDIATE_DIR = BASE_DIR / "intermediate"
SPECTRA_CACHE_DIR = INTERMEDIATE_DIR / "spectra_cache"

# Official DR4 Vega zero-points (e-/s -> Vega mag) used in prior verified turns
DR4_ZP_VEGA = {"G": 25.623715, "BP": 25.331338, "RP": 24.774657}

# Key Paper 1 targets & baseline exclusion windows (days relative to disc_mjd)
TARGETS = {
    "ASASSN-15lh": {
        "source_id": 6408878249799922304,
        "disc_mjd": 57187.0,
        "base_pre": 120.0,
        "base_post": 750.0,
        "select_dt": [-42.1, 16.7],
    },
    "SN2017hcc": {
        "source_id": 2421760195100133632,
        "disc_mjd": 58028.0,
        "base_pre": 120.0,
        "base_post": 750.0,
        "select_dt": [57.8, 280.1, 666.2],
    },
    "SN2015da": {
        "source_id": 1496996424227576192,
        "disc_mjd": 57031.0,
        "base_pre": 120.0,
        "base_post": 750.0,
        "select_dt": [76.8, 216.5, 726.3],
    },
    "AT2017kjm": {
        "source_id": 1664434796548366848,
        "disc_mjd": 58000.0,
        "base_pre": 120.0,
        "base_post": 450.0,
        "select_dt": [11.0, 38.6, 72.9],
    },
}

# Gaia epoch time -> MJD offset (TCB-approx per Gaia archive convention)
GAIA_TIME_MJD_OFFSET = 55197.0


def load_dr4_dispersion_and_response() -> Dict[str, Dict[str, np.ndarray]]:
    """Load official GaiaXPy 3.0.0 DR4 dispersion table & basic response curves."""
    if GAIAXPY_ROOT is None:
        raise RuntimeError("GaiaXPy is not installed; cannot load DR4 dispersion table.")

    disp_csv = GAIAXPY_ROOT / "config/dispersion/TabulatedDispersionFunction-DR4-v461zv198u.csv"
    df = pd.read_csv(disp_csv, comment="#")

    out: Dict[str, Dict[str, np.ndarray]] = {}
    for band, pwl_col, resp_file in [
        ("BP", "bp_pwl", "bp_dr4_v461z-q15_response.npz"),
        ("RP", "rp_pwl", "rp_dr4_v198u-q18_response.npz"),
    ]:
        sub = df[["wl_nm", pwl_col]].dropna().copy()
        # Sort by ascending pseudo-wavelength for np.interp
        sub = sub.sort_values(pwl_col)
        pwl = sub[pwl_col].to_numpy(dtype=float)
        wl = sub["wl_nm"].to_numpy(dtype=float)

        resp_npz = np.load(
            GAIAXPY_ROOT / "config/calibrator_config/dr4/basic" / resp_file,
            allow_pickle=True,
        )
        # data has shape (2, N): row 0 = wl_nm, row 1 = response
        rdata = np.asarray(resp_npz["data"], dtype=float)
        r_wl = rdata[0]
        r_val = rdata[1]
        order = np.argsort(r_wl)
        r_wl, r_val = r_wl[order], r_val[order]

        out[band] = {
            "pwl": pwl,
            "wl_nm": wl,
            "resp_wl_nm": r_wl,
            "resp_val": r_val,
        }
    return out


def pwl_to_wl_nm(pwl: np.ndarray, disp_band: Dict[str, np.ndarray]) -> np.ndarray:
    """Interpolate official DR4 pseudo-wavelength -> physical wavelength (nm)."""
    return np.interp(pwl, disp_band["pwl"], disp_band["wl_nm"], left=np.nan, right=np.nan)


def safe_array(val) -> np.ndarray:
    """Convert VOTable/object column cell to 1D float array (empty -> nan)."""
    if val is None:
        return np.array([], dtype=float)
    try:
        arr = np.ma.filled(val, np.nan)
        return np.asarray(arr, dtype=float).ravel()
    except Exception:
        return np.array([], dtype=float)


def safe_mask(val, length: int) -> np.ndarray:
    """DR4 supplies indices of rejected samples, not a vector of 0/1 flags."""
    mask = np.zeros(length, dtype=bool)
    if val is None or length == 0:
        return mask
    a = np.ma.asarray(val).compressed()
    if a.size == 0:
        return mask
    if a.dtype.kind == "b" and a.size == length:
        return a
    if not np.isfinite(a).all() or (a != a.astype(int)).any() or (a < 0).any() or (a >= length).any():
        raise ValueError("Invalid XP masked sample indices")
    mask[a.astype(int)] = True
    return mask


def extract_xp_dataframe(pkl_path: Path) -> pd.DataFrame:
    """Load cached EPOCH_SPECTRUM_XP pickle into a unified DataFrame."""
    with open(pkl_path, "rb") as f:
        obj = pickle.load(f)
    if isinstance(obj, pd.DataFrame):
        return obj
    if isinstance(obj, dict):
        dfs = []
        for k, v in obj.items():
            if hasattr(v, "to_pandas"):
                dfs.append(v.to_pandas())
            elif isinstance(v, list):
                for item in v:
                    if hasattr(item, "to_pandas"):
                        dfs.append(item.to_pandas())
                    elif isinstance(item, pd.DataFrame):
                        dfs.append(item)
            elif isinstance(v, pd.DataFrame):
                dfs.append(v)
        if dfs:
            return pd.concat(dfs, ignore_index=True)
    raise ValueError(f"Unrecognized pickle format in {pkl_path}: {type(obj)}")


def build_band_grid(
    df: pd.DataFrame,
    band: str,
    disc_mjd: float,
    base_pre: float,
    base_post: float,
    disp_band: Dict[str, np.ndarray],
) -> Dict:
    """Build common pseudo-wavelength grid and quiescent host baseline for BP or RP."""
    p = band.lower()
    time_col = f"{p}_obs_time"
    pwl_col = f"{p}_pseudo_wavelength"
    flx_col = f"{p}_flux"
    err_col = f"{p}_flux_error"
    msk_col = f"{p}_masked_samples"

    # Common DR4 pseudo-wavelength grid spanning valid overlapping samples
    # Collect all finite unmasked pwl values from valid rows
    rows = []
    for _, row in df.iterrows():
        t_gaia = row.get(time_col, np.nan)
        if t_gaia is None or not np.isfinite(float(t_gaia)):
            continue
        mjd = float(t_gaia) + GAIA_TIME_MJD_OFFSET
        dt = mjd - disc_mjd
        pwl = safe_array(row.get(pwl_col))
        flx = safe_array(row.get(flx_col))
        err = safe_array(row.get(err_col))
        if pwl.size == 0 or flx.size != pwl.size:
            continue
        bad = safe_mask(row.get(msk_col), pwl.size) | (~np.isfinite(pwl)) | (~np.isfinite(flx))
        if np.sum(~bad) < 5:
            continue
        rows.append({
            "transit_id": row.get("transit_id", None),
            "mjd": mjd,
            "dt": dt,
            "pwl": pwl[~bad],
            "flx": flx[~bad],
            "err": err[~bad] if err.size == pwl.size else np.full(np.sum(~bad), np.nan),
        })

    if not rows:
        return {"rows": [], "base_pwl": np.array([]), "base_wl_nm": np.array([]), "base_med": np.array([]), "base_mad": np.array([]), "n_base": 0}

    # Establish common pwl grid using 10th-90th percentile coverage or fixed 60-pt range
    base_rows = [r for r in rows if (r["dt"] < -base_pre) or (r["dt"] > base_post)]
    ref_rows = base_rows if base_rows else rows
    pmin = max(np.nanmin(disp_band["pwl"]), np.nanmedian([r["pwl"].min() for r in ref_rows]))
    pmax = min(np.nanmax(disp_band["pwl"]), np.nanmedian([r["pwl"].max() for r in ref_rows]))
    common_pwl = np.linspace(pmin, pmax, 60)
    common_wl = pwl_to_wl_nm(common_pwl, disp_band)

    # Interpolate each baseline epoch onto common_pwl
    base_stack = []
    for r in base_rows:
        order = np.argsort(r["pwl"])
        interp_f = np.interp(common_pwl, r["pwl"][order], r["flx"][order], left=np.nan, right=np.nan)
        base_stack.append(interp_f)

    if base_stack:
        arr = np.vstack(base_stack)
        base_med = np.nanmedian(arr, axis=0)
        base_mad = 1.4826 * np.nanmedian(np.abs(arr - base_med[None, :]), axis=0)
    else:
        base_med = np.full_like(common_pwl, np.nan)
        base_mad = np.full_like(common_pwl, np.nan)

    return {
        "rows": rows,
        "base_pwl": common_pwl,
        "base_wl_nm": common_wl,
        "base_med": base_med,
        "base_mad": base_mad,
        "n_base": len(base_rows),
    }


def planck_flambda(wl_nm: np.ndarray, T_K: float) -> np.ndarray:
    """Relative Planck B_lambda(T) up to scale factor."""
    h = 6.62607015e-34
    c = 2.99792458e8
    kB = 1.380649e-23
    wl_m = wl_nm * 1e-9
    x = np.clip(h * c / (wl_m * kB * T_K), 1e-4, 700.0)
    return (1.0 / (wl_m ** 5)) / (np.exp(x) - 1.0)


def fit_blackbody_color_temp(bp_wl: np.ndarray, bp_dflx: np.ndarray, bp_resp: np.ndarray,
                             rp_wl: np.ndarray, rp_dflx: np.ndarray, rp_resp: np.ndarray) -> Tuple[float, float]:
    """
    Simple grid-search blackbody temperature diagnostic using relative
    response-weighted BP and RP difference fluxes in core passband regions.
    Returns (T_best_K, ratio_obs_bp_to_rp).
    Note: Uncorrected for PhotPipe absolute response normalization -> treat as
    qualitative / lower-limit diagnostic only.
    """
    # Use core high-response regions (BP: 380-630 nm, RP: 660-950 nm)
    bp_ok = np.isfinite(bp_wl) & np.isfinite(bp_dflx) & np.isfinite(bp_resp) & (bp_wl >= 380) & (bp_wl <= 630) & (bp_resp > 0.2 * np.nanmax(bp_resp))
    rp_ok = np.isfinite(rp_wl) & np.isfinite(rp_dflx) & np.isfinite(rp_resp) & (rp_wl >= 660) & (rp_wl <= 950) & (rp_resp > 0.2 * np.nanmax(rp_resp))

    if np.sum(bp_ok) < 5 or np.sum(rp_ok) < 5:
        return np.nan, np.nan

    bp_o = np.argsort(bp_wl[bp_ok])
    rp_o = np.argsort(rp_wl[rp_ok])
    obs_bp = np.trapezoid(bp_dflx[bp_ok][bp_o], bp_wl[bp_ok][bp_o]) if hasattr(np, "trapezoid") else np.trapz(bp_dflx[bp_ok][bp_o], bp_wl[bp_ok][bp_o])
    obs_rp = np.trapezoid(rp_dflx[rp_ok][rp_o], rp_wl[rp_ok][rp_o]) if hasattr(np, "trapezoid") else np.trapz(rp_dflx[rp_ok][rp_o], rp_wl[rp_ok][rp_o])
    if obs_bp <= 0 or obs_rp <= 0:
        # Handle extreme blue cases where RP excess is consistent with 0 or negative
        return np.inf if obs_bp > 0 else np.nan, obs_bp / max(obs_rp, 1e-6) if obs_rp != 0 else np.inf

    ratio_obs = obs_bp / obs_rp
    T_grid = np.geomspace(3000.0, 100000.0, 400)
    ratios_mod = []
    for T in T_grid:
        mb = np.trapezoid(planck_flambda(bp_wl[bp_ok][bp_o], T) * bp_resp[bp_ok][bp_o], bp_wl[bp_ok][bp_o]) if hasattr(np, "trapezoid") else np.trapz(planck_flambda(bp_wl[bp_ok][bp_o], T) * bp_resp[bp_ok][bp_o], bp_wl[bp_ok][bp_o])
        mr = np.trapezoid(planck_flambda(rp_wl[rp_ok][rp_o], T) * rp_resp[rp_ok][rp_o], rp_wl[rp_ok][rp_o]) if hasattr(np, "trapezoid") else np.trapz(planck_flambda(rp_wl[rp_ok][rp_o], T) * rp_resp[rp_ok][rp_o], rp_wl[rp_ok][rp_o])
        ratios_mod.append(mb / mr if mr > 0 else np.inf)
    ratios_mod = np.array(ratios_mod)
    idx = int(np.argmin(np.abs(np.log10(ratios_mod) - np.log10(ratio_obs))))
    return float(T_grid[idx]), float(ratio_obs)


def main():
    parser = argparse.ArgumentParser(description="Gaia DR4 EPOCH_SPECTRUM_XP wavelength calibration wrapper.")
    parser.add_argument("--photpipe-lib", type=str, default=None,
                        help="Optional path to ESA DR4 ~2GB PhotPipe calibration HDF5 library. Full mode uses intermediate/xp/*.xml and --output-dir.")
    parser.add_argument("--output-dir", type=Path, default=BASE_DIR / "output")
    parser.add_argument("--cache-dir", type=str, default=str(SPECTRA_CACHE_DIR))
    parser.add_argument("--out-csv", type=str, default=str(INTERMEDIATE_DIR / "xp_cal_results.csv"))
    parser.add_argument("--out-pkl", type=str, default=str(INTERMEDIATE_DIR / "xp_cal_spectra.pkl"))
    args = parser.parse_args()

    mode = "DR4_DISPERSION_MAPPED_RELATIVE"
    if args.photpipe_lib:
        from paper1_xp import run
        from paper1_bands import build, run as bin_fit, BINS
        from paper1_checks import run as validation
        run(Path(args.photpipe_lib), args.output_dir)
        if not BINS.exists():
            build()
        bin_fit(args.output_dir)
        validation(args.output_dir)
        from paper1_sensitivity import run as sensitivity
        sensitivity(args.output_dir)
        return
    print("Legacy relative spectra only. For Paper 1 pass --photpipe-lib.")

    disp = load_dr4_dispersion_and_response()
    cache_dir = Path(args.cache_dir)

    summary_rows: List[Dict] = []
    cal_payload: Dict[str, Dict] = {}

    for name, cfg in TARGETS.items():
        sid = cfg["source_id"]
        pkl_path = cache_dir / f"EPOCH_SPECTRUM_XP_{sid}.pkl"
        if not pkl_path.exists():
            print(f"[WARN] Missing cache for {name}: {pkl_path}")
            continue

        df = extract_xp_dataframe(pkl_path)
        bp_grid = build_band_grid(df, "BP", cfg["disc_mjd"], cfg["base_pre"], cfg["base_post"], disp["BP"])
        rp_grid = build_band_grid(df, "RP", cfg["disc_mjd"], cfg["base_pre"], cfg["base_post"], disp["RP"])

        bp_resp_on_grid = np.interp(bp_grid["base_wl_nm"], disp["BP"]["resp_wl_nm"], disp["BP"]["resp_val"], left=np.nan, right=np.nan) if bp_grid["base_wl_nm"].size else np.array([])
        rp_resp_on_grid = np.interp(rp_grid["base_wl_nm"], disp["RP"]["resp_wl_nm"], disp["RP"]["resp_val"], left=np.nan, right=np.nan) if rp_grid["base_wl_nm"].size else np.array([])

        cal_payload[name] = {
            "mode": mode,
            "gaiaxpy_version": GAIAXPY_VERSION,
            "bp_wl_nm": bp_grid["base_wl_nm"],
            "rp_wl_nm": rp_grid["base_wl_nm"],
            "bp_resp": bp_resp_on_grid,
            "rp_resp": rp_resp_on_grid,
            "n_base_bp": bp_grid["n_base"],
            "n_base_rp": rp_grid["n_base"],
            "epochs": {},
        }

        print(f"\n=== {name} (sid={sid}, n_base BP={bp_grid['n_base']}, RP={rp_grid['n_base']}) ===")
        for target_dt in cfg["select_dt"]:
            # Find nearest BP and RP epoch within 1.5 days
            bp_match = min(bp_grid["rows"], key=lambda r: abs(r["dt"] - target_dt)) if bp_grid["rows"] else None
            if bp_match and abs(bp_match["dt"] - target_dt) > 2.5:
                bp_match = None
            rp_match = min(rp_grid["rows"], key=lambda r: abs(r["dt"] - target_dt)) if rp_grid["rows"] else None
            if rp_match and abs(rp_match["dt"] - target_dt) > 2.5:
                rp_match = None

            if bp_match and rp_match and bp_match['transit_id'] != rp_match['transit_id']:
                print(f"[WARN] No same-transit pair near {target_dt} d")
                continue
            bp_dflx = np.full_like(bp_grid["base_pwl"], np.nan)
            rp_dflx = np.full_like(rp_grid["base_pwl"], np.nan)

            if bp_match and bp_grid["n_base"] > 0:
                o = np.argsort(bp_match["pwl"])
                f_i = np.interp(bp_grid["base_pwl"], bp_match["pwl"][o], bp_match["flx"][o], left=np.nan, right=np.nan)
                bp_dflx = f_i - bp_grid["base_med"]
            if rp_match and rp_grid["n_base"] > 0:
                o = np.argsort(rp_match["pwl"])
                f_i = np.interp(rp_grid["base_pwl"], rp_match["pwl"][o], rp_match["flx"][o], left=np.nan, right=np.nan)
                rp_dflx = f_i - rp_grid["base_med"]

            # Valid wavelength ranges & integrated excess
            bp_fin = np.isfinite(bp_dflx) & np.isfinite(bp_grid["base_wl_nm"])
            rp_fin = np.isfinite(rp_dflx) & np.isfinite(rp_grid["base_wl_nm"])

            bp_sum = float(np.nansum(bp_dflx)) if np.any(bp_fin) else np.nan
            rp_sum = float(np.nansum(rp_dflx)) if np.any(rp_fin) else np.nan
            bp_wl_min = float(np.nanmin(bp_grid["base_wl_nm"][bp_fin])) if np.any(bp_fin) else np.nan
            bp_wl_max = float(np.nanmax(bp_grid["base_wl_nm"][bp_fin])) if np.any(bp_fin) else np.nan
            rp_wl_min = float(np.nanmin(rp_grid["base_wl_nm"][rp_fin])) if np.any(rp_fin) else np.nan
            rp_wl_max = float(np.nanmax(rp_grid["base_wl_nm"][rp_fin])) if np.any(rp_fin) else np.nan

            # Simple H-alpha window (640-675 nm) vs continuum check in RP/BP overlap
            t_bb_k, ratio_obs = fit_blackbody_color_temp(
                bp_grid["base_wl_nm"], bp_dflx, bp_resp_on_grid,
                rp_grid["base_wl_nm"], rp_dflx, rp_resp_on_grid,
            )

            cal_payload[name]["epochs"][target_dt] = {
                "bp_dt": bp_match["dt"] if bp_match else np.nan,
                "rp_dt": rp_match["dt"] if rp_match else np.nan,
                "bp_mjd": bp_match["mjd"] if bp_match else np.nan,
                "rp_mjd": rp_match["mjd"] if rp_match else np.nan,
                "bp_dflx": bp_dflx,
                "rp_dflx": rp_dflx,
                "bp_sum": bp_sum,
                "rp_sum": rp_sum,
                "t_bb_diag_K": t_bb_k,
                "ratio_core_bp_rp": ratio_obs,
            }

            summary_rows.append({
                "target_name": name,
                "source_id": sid,
                "cal_mode": mode,
                "gaiaxpy_version": GAIAXPY_VERSION,
                "target_dt_d": target_dt,
                "bp_actual_dt_d": round(bp_match["dt"], 2) if bp_match else np.nan,
                "rp_actual_dt_d": round(rp_match["dt"], 2) if rp_match else np.nan,
                "bp_wl_range_nm": f"{bp_wl_min:.0f}-{bp_wl_max:.0f}" if np.isfinite(bp_wl_min) else "NaN",
                "rp_wl_range_nm": f"{rp_wl_min:.0f}-{rp_wl_max:.0f}" if np.isfinite(rp_wl_min) else "NaN",
                "bp_n_valid": int(np.sum(bp_fin)),
                "rp_n_valid": int(np.sum(rp_fin)),
                "dBP_sum_e_per_s": round(bp_sum, 1) if np.isfinite(bp_sum) else np.nan,
                "dRP_sum_e_per_s": round(rp_sum, 1) if np.isfinite(rp_sum) else np.nan,
                "dBP_over_dRP": round(bp_sum / rp_sum, 3) if (np.isfinite(bp_sum) and np.isfinite(rp_sum) and rp_sum != 0) else np.nan,
                "T_bb_diag_K": round(t_bb_k, 0) if np.isfinite(t_bb_k) else ("inf_extreme_blue" if t_bb_k == np.inf else np.nan),
                "core_ratio_bp_rp": round(ratio_obs, 3) if np.isfinite(ratio_obs) else np.nan,
            })

            print(
                f"  dt~{target_dt:+.1f}d: BP({int(np.sum(bp_fin))} pts, sum={bp_sum:+.1f}), "
                f"RP({int(np.sum(rp_fin))} pts, sum={rp_sum:+.1f}), "
                f"T_bb_diag={t_bb_k}"
            )

    if not summary_rows:
        raise FileNotFoundError("No usable relative XP caches. See Paper 1 instructions.")
    Path(args.out_csv).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summary_rows).to_csv(args.out_csv, index=False)
    with open(args.out_pkl, "wb") as f:
        pickle.dump(cal_payload, f)
    print(f"\n[SAVED] {args.out_csv}")
    print(f"[SAVED] {args.out_pkl}")


if __name__ == "__main__":
    main()
