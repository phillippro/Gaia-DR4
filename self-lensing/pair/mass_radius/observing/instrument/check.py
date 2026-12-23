"""Check count tables, aperture fractions, timing assumptions, and standard ETC references."""

from pathlib import Path
import pandas as pd
import numpy as np

here = Path(__file__).resolve().parent


def check():
    tbl = pd.read_csv(here / "rates.csv").set_index(["model", "quantity"])
    rows = []
    for tag in ["native", "inflated", "uvfree", "fixed_native", "fixed_inflated"]:
        d = pd.read_csv(here / (tag + ".csv.gz"))
        src = pd.read_csv(
            here.parents[1] / "results" / (tag.removeprefix("fixed_") + ".csv.gz")
        )
        np.testing.assert_array_equal(d["index"], np.arange(len(src)))
        for b in ["F150LP", "F225W"]:
            rate = d[b + "_total"]
            assert (d[b + "_global"] >= rate).all()
            np.testing.assert_allclose(
                rate, d[b + "_primary"] + d[b + "_WD"] + d[b + "_extra"], rtol=1e-8
            )
            np.testing.assert_allclose(d[b + "_WD"] / rate, d[b + "_depth"], rtol=1e-8)
            assert (d[b + "_depth"].between(0, 1)).all()
            assert (d[b + "_red4"] < d[b + "_red3"]).all()
            for key in [b + "_total", b + "_depth"]:
                np.testing.assert_allclose(
                    tbl.loc[(tag, key), "p50"], d[key].median(), rtol=1e-8
                )
            count = rate.median()
            if b == "F150LP":
                dt = 120
                background = 0.1317 * np.pi * 0.30**2 * dt
                read = 0.0
                n = 15
                time = 6.5 * 60 + 84 + (n - 1) * 36 + n * dt
            else:
                dt = 150
                n_pix = 45.0
                background = 20 * n_pix
                read = 3.2**2 * n_pix
                n = 8
                time = 6.5 * 60 + 156 + (n - 1) * 126 + n * (dt + 12)
            frac = np.sqrt(dt * count + background + read) / (dt * count)
            rows.append(
                dict(
                    model=tag,
                    band=b,
                    exposure_s=dt,
                    frames=n,
                    total_min=time / 60.0,
                    source=dt * count,
                    background=background,
                    read_variance=read,
                    single_exposure_error=frac,
                    orbit_error=frac / np.sqrt(n),
                    max_global_rate=d[b + "_global"].max(),
                )
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ref = check()
    ref.to_csv(here / "noise_reference.csv", index=False, float_format="%.9g")
    print(
        ref.query("model.str.startswith('fixed')", engine="python").to_string(
            index=False
        )
    )
