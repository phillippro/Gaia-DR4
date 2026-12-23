"""Download TESS QLP for two independent-extraction comparisons."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# The named TIC data are available in the public QLP archive.
import pandas as pd

from tess_fetch import pipeline

STARS = {
    "5583084926455785728": (52869343, (6, 7, 33, 34, 87, 108, 109, 110)),
    "668547707285277440": (63082902, (44, 45, 46, 71, 72, 1751)),
}


def get(spec):
    sid, tic, sec = spec
    name = f"hlsp_qlp_tess_ffi_s{sec:04d}-{tic:016d}_tess_v01_llc.fits"
    try:
        d, _ = pipeline(
            {
                "source_id": sid,
                "sector": sec,
                "tic": tic,
                "filename": name,
                "method": "QLP_SAP",
            }
        )
        d.to_csv(f"qlp_{sid}_{sec}.csv.gz", index=False, float_format="%.12g")
        print(sid, sec, len(d), flush=True)
    except OSError as exc:
        print(sid, sec, str(exc)[:120], flush=True)


if __name__ == "__main__":
    items = [(sid, tic, s) for sid, (tic, ss) in STARS.items() for s in ss]
    with ThreadPoolExecutor(6) as p:
        list(p.map(get, items))
    for sid in STARS:
        paths = sorted(Path.cwd().glob("qlp_" + sid + "_*.csv.gz"))
        if paths:
            pd.concat([pd.read_csv(p) for p in paths]).sort_values("t").to_csv(
                f"qlp_{sid}.csv.gz", index=False, float_format="%.12g"
            )
