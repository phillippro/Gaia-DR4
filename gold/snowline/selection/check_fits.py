"""Refit 38 unmodified Gaia DR4 time series. No injection labels enter a fit."""
from pathlib import Path
import gzip
import json
import time

import numpy as np
import pandas as pd
import gaiamock
import gaiamock.dr4 as dr
from gaiamock.dr4.catalog import c_funcs

HERE = Path(__file__).resolve().parent
CHECK = HERE / "inputs/checks"
# Four archived outputs in gjcc-multipeak/example/check.py at 90359cd1.
EXAMPLE = {
    2116691932242917888: (1, 1139.1322916420131),
    2900376472800108928: (0, 267.9909174886392),
    612763705675273856: (1, 111.08444825459408),
    5989227994750327040: (0, np.nan),
}


def check():
    if gaiamock.__version__ != "1.1.0":
        raise ValueError("Use the released gaiamock 1.1.0 to reproduce historical uncertainties")
    c_funcs()
    ref = pd.read_csv(CHECK / "openorbit.csv", index_col="source_id")
    rows = []
    for name in ("SB", "epoch"):
        with gzip.open(CHECK / (name + ".json.gz")) as f:
            data = json.load(f)
        assert {int(i) for i in data} == (set(EXAMPLE) if name == "SB" else set(ref.index))
        for sid, d in sorted(data.items()):
            i = int(sid)
            x = d["epochs"]
            g = {k: v if v is not None else np.nan for k, v in d["metadata"].items()}
            assert i == g["source_id"]
            r = dr.fit_catalog_solution(
                *[x[k] for k in ("t_ast_yr", "psi", "plx_factor", "ast_obs", "ast_err")],
                g["phot_g_mean_mag"],
                g["bp_rp"],
                g["tentative_parallax_bias"],
                source_id=i,
                transit_id=x["transit_id"],
                ipd_frac_multi_peak=g["ipd_frac_multi_peak"],
                perspective=dr.perspective_inputs(g),
                run_jackknife="auto",
            )
            assert np.isclose(r["k"], d["summary"]["k"], rtol=1e-6)
            if name == "SB":
                published, p = EXAMPLE[i]
                bits = np.nan
            else:
                published = int(ref.at[i, "matched"])
                p, bits = ref.at[i, "period_days"], ref.at[i, "flag_bits"]
            q = r.get("period_days", np.nan)
            rows.append(
                dict(
                    source_id=i,
                    reference="example" if name == "SB" else "OpenOrbit_v2.4",
                    published=published,
                    ref_days=p,
                    ref_bits=bits,
                    admitted=int(r["in_catalog"]),
                    status=r["status"],
                    refit_days=q,
                    refit_bits=r.get("flag_bits", np.nan),
                    relative_error=q / p - 1.0,
                    n=len(x["ast_err"]),
                )
            )
    a = pd.DataFrame(rows)
    assert len(a) == a.source_id.nunique() == 38
    return a


if __name__ == "__main__":
    start = time.time()
    a = check()
    print(pd.crosstab([a.reference, a.published], a.admitted))
    print(a[a.ref_days.notna() | a.admitted.eq(1)].to_string(index=False))
    print("Elapsed seconds", round(time.time() - start, 2))
    a.to_csv(CHECK / "refit_check.tsv", sep="\t", index=False, float_format="%.12g")
