"""Reconcile the number of usable transits and the number retained by the orbit fit."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import OUTPUT, require, write
from dr4_epochs import DIRECT
from real_dr4 import series
from volume import VOLUME
from volume_catalogue import release


def regenerate(folder):
    """Recompute the keep mask missing from the initial 1,536-star real-data summary."""
    import gaiamock.dr4 as dr

    rows = []
    for k in ("sky_a", "sky_b"):
        z = pd.read_parquet(folder / (k + "_real.parquet")).set_index("source_id")
        g = pd.read_csv(
            folder / (k + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
        )
        e = pd.read_parquet(folder / (k + "_epochs.parquet"))
        for sid, a in e[e.source_id.isin(z.index[z.admitted])].groupby("source_id"):
            s = g.loc[sid]
            t, psi, pf, y, err, tid = series(a)
            r = dr.fit_catalog_solution(
                t,
                psi,
                pf,
                y,
                err,
                s.phot_g_mean_mag,
                s.bp_rp,
                s.tentative_parallax_bias,
                source_id=int(sid),
                transit_id=tid,
                ipd_frac_multi_peak=s.ipd_frac_multi_peak,
                run_jackknife="auto",
                perspective=dr.perspective_inputs(s),
            )
            require(r["in_catalog"] and r["flag_bits"] == z.at[sid, "bits"], "Changed acceptance")
            np.testing.assert_allclose(r["period_days"], z.at[sid, "period_days"], rtol=1.0e-6)
            require(
                len(r["keep"]) == len(a) and sum(~r["keep"]) == r["n_clipped"], "Invalid clipping"
            )
            rows.append(dict(source_id=int(sid), keep=np.packbits(r["keep"]).tobytes()))
        print(k, len(rows), "cumulative refits", flush=True)
    pd.DataFrame(rows).to_parquet(folder / "keep.parquet", index=False, compression="zstd")


def run(folder, dest):
    _, cat = release()
    checks = pd.read_parquet(folder / "keep.parquet").set_index("source_id")
    records = []
    for tag in ("target", "edge", "wide", "field", "validation", "sky_a", "sky_b", "surveyextra"):
        dr = folder if tag.startswith("sky_") or tag == "surveyextra" else DIRECT
        z = pd.read_parquet(dr / (tag + "_real.parquet")).set_index("source_id")
        # All 252 guard sources have a released orbit. Compare agreement even for a local rejection.
        q = z.copy() if tag == "surveyextra" else z[z.admitted].copy()
        if tag.startswith("sky_"):
            q = q.join(checks)
        require(q.keep.notna().all() and q.index.is_unique, "Missing clipping mask")
        y = cat.loc[q.index]
        n = np.array(
            [
                np.unpackbits(np.frombuffer(k.keep, dtype=np.uint8), count=k.n).sum()
                for k in q.itertuples()
            ],
            dtype=int,
        )
        np.testing.assert_array_equal(n, y.n_epochs)
        if tag != "surveyextra":
            np.testing.assert_array_equal(q.bits, y.flag_bits)
        else:
            require(y.flag_bits.eq(0).all(), "Unexpected released mask")
        np.testing.assert_allclose(q.period_days, y.period_days, rtol=1.0e-6)
        np.testing.assert_allclose(q.mass_function_msun, y.mass_function_msun, rtol=1.0e-5)
        records.append(
            dict(
                sample=tag,
                stars=len(z),
                admitted=q.admitted.sum(),
                published=len(q),
                matched_masks=int(q.bits.eq(y.flag_bits).sum()),
                usable=q.n.sum(),
                retained=n.sum(),
                sources_clipped=(q.n > n).sum(),
                clipped=(q.n - n).sum(),
                verified=(n == y.n_epochs).sum(),
                max_period_delta=abs(q.period_days / y.period_days - 1.0).max(),
                max_mass_function_delta=abs(
                    q.mass_function_msun / y.mass_function_msun - 1.0
                ).max(),
            )
        )
    write(records, "epoch_retention", dest)
    print(pd.DataFrame(records).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--refit", action="store_true")
    p.add_argument("--prepare-only", action="store_true")
    a = p.parse_args()
    if a.refit:
        regenerate(a.folder)
    if not a.prepare_only:
        run(a.folder, a.out)
