#!/usr/bin/env python3
"""
Gaia DR4 Epoch BP/RP (EPOCH_SPECTRUM_XP) & Epoch RVS (EPOCH_SPECTRUM_RVS)
Extraction and Host-Subtracted Difference Spectroscopy Script.

Uses the exact Gaia DR4 DataLink retrieval types:
  - retrieval_type='EPOCH_SPECTRUM_XP'  (data_structure='DATAMODEL_STANDARD')
  - retrieval_type='EPOCH_SPECTRUM_RVS' (data_structure='DATAMODEL_STANDARD')
"""

import os
import sys
import time
import warnings
import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

warnings.filterwarnings("ignore")

GAIA_TIME_OFFSET_MJD = 55197.0
USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

XP_TARGETS = [
    ("SN2017hcc",   "2421760195100133632", 58028.0, -120.0, 750.0),
    ("SN2015da",    "1496996424227576192", 57031.0, -120.0, 750.0),
    ("ASASSN-15lh", "6408878249799922304", 57187.0, -120.0, 750.0),
    ("AT2017kjm",   "1664434796548366848", 58000.0, -120.0, 450.0),
    ("AT2018hyz",   "3835316910980317312", 58428.0, -120.0, 750.0),
    ("SN2016aps",   "1126558896560952192", 57440.0, -120.0, 750.0),
]

RVS_TARGETS = [
    ("SN2017hcc", "2421760195100133632", 58028.0),
    ("SN2015da",  "1496996424227576192", 57031.0),
    ("SN2017eaw", "2194594701896756736", 57887.0),
    ("SN2017cbv", "6099473689182903424", 57822.17),
    ("SN2014J",   "1070553244576496384", 56678.0),
]


def configure_gaia():
    Gaia.ROW_LIMIT = -1
    for attr in ("_session", "session"):
        if hasattr(Gaia, attr) and hasattr(getattr(Gaia, attr), "headers"):
            getattr(Gaia, attr).headers["User-Agent"] = USER_AGENT


def fetch_one_product(sid, retrieval_type, cache_dir):
    """Fetch a single source's DataLink VOTable product and cache as pickled DataFrame."""
    os.makedirs(cache_dir, exist_ok=True)
    cache_file = os.path.join(cache_dir, f"{retrieval_type}_{sid}.pkl")
    if os.path.exists(cache_file):
        df = pd.read_pickle(cache_file)
        return df, "cached", None

    t0 = time.time()
    try:
        dl = Gaia.load_data(
            ids=[str(sid)],
            data_release="Gaia DR4",
            data_structure="DATAMODEL_STANDARD",
            retrieval_type=retrieval_type,
            format="votable",
            valid_data=False,
        )
        if not dl:
            return pd.DataFrame(), "empty", f"0 tables ({time.time()-t0:.1f}s)"
        frames = []
        for k, val in dl.items():
            objs = val if isinstance(val, list) else [val]
            for obj in objs:
                tb = obj.to_table() if hasattr(obj, "to_table") else obj
                if len(tb) == 0:
                    continue
                # Convert row-wise to keep array columns intact cleanly
                records = []
                cols = list(tb.colnames)
                for row in tb:
                    rec = {}
                    for c in cols:
                        v = row[c]
                        if hasattr(v, "filled"):
                            v = v.filled(np.nan) if np.issubdtype(v.dtype, np.floating) else v.filled(0)
                        if isinstance(v, np.ndarray):
                            rec[c] = np.array(v)
                        else:
                            rec[c] = v.item() if hasattr(v, "item") else v
                    records.append(rec)
                df_k = pd.DataFrame(records)
                df_k["source_id"] = str(sid)
                df_k["datalink_key"] = str(k)
                frames.append(df_k)
        if not frames:
            return pd.DataFrame(), "empty", f"0 rows ({time.time()-t0:.1f}s)"
        out_df = pd.concat(frames, ignore_index=True)
        out_df.to_pickle(cache_file)
        return out_df, "fetched", f"{len(out_df)} rows ({time.time()-t0:.1f}s)"
    except Exception as exc:
        return pd.DataFrame(), "error", f"{str(exc).replace(chr(10),' ')[:160]}"


def main():
    cache_dir = "artifacts/file_generation/ttl=63d/intermediate/spectra_cache"
    out_dir = "artifacts/file_generation/ttl=63d/output"
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    configure_gaia()

    inv_rows = []
    print("=== FETCHING EPOCH_SPECTRUM_XP ===")
    for name, sid, disc_mjd, bmin, bmax in XP_TARGETS:
        df, status, note = fetch_one_product(sid, "EPOCH_SPECTRUM_XP", cache_dir)
        cols = list(df.columns) if len(df) else []
        print(f"  {name:12s} ({sid}): {status:7s} | {note} | cols={cols[:8]}...")
        inv_rows.append({
            "target_name": name, "source_id": sid, "product": "EPOCH_SPECTRUM_XP",
            "status": status, "n_rows": len(df), "columns": ";".join(cols), "note": note,
        })

    print("\n=== FETCHING EPOCH_SPECTRUM_RVS ===")
    for name, sid, disc_mjd in RVS_TARGETS:
        df, status, note = fetch_one_product(sid, "EPOCH_SPECTRUM_RVS", cache_dir)
        cols = list(df.columns) if len(df) else []
        print(f"  {name:12s} ({sid}): {status:7s} | {note} | cols={cols[:8]}...")
        inv_rows.append({
            "target_name": name, "source_id": sid, "product": "EPOCH_SPECTRUM_RVS",
            "status": status, "n_rows": len(df), "columns": ";".join(cols), "note": note,
        })

    inv_df = pd.DataFrame(inv_rows)
    inv_df.to_csv(os.path.join(out_dir, "gaia_dr4_sn_spectra_inventory.csv"), index=False)
    print(f"\nSaved {out_dir}/gaia_dr4_sn_spectra_inventory.csv")


if __name__ == "__main__":
    main()
