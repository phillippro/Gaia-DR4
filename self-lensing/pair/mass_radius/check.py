"""Fast checks of the frozen results (no compiler, chains or pixel downloads)."""

from pathlib import Path
import numpy as np
import pandas as pd


def check():
    home = Path(__file__).resolve().parent
    r = home / "results"
    diagnostics = pd.read_csv(r / "diagnostics.csv").set_index("model")
    assert len(diagnostics) == 12 and diagnostics.ensembles.eq(2).all()
    assert (diagnostics.max_split_proxy < 1.1).all()
    table = pd.read_csv(r / "intervals.csv").set_index(["model", "parameter"])
    for mod in diagnostics.index:
        f = r / ("native.csv.gz" if mod == "joint" else mod + ".csv.gz")
        d = pd.read_csv(f)
        assert set(d.rep) == {0, 1}
        fm = d.P * 86400 * d.K**3 * (1 - d.e**2) ** 1.5 / (2 * np.pi * 1.32712440018e11)
        np.testing.assert_allclose(
            fm, d.M2**3 * (1 - d.abs_cos**2) ** 1.5 / (d.M2 + d.M1) ** 2, rtol=2e-6
        )
        np.testing.assert_allclose(d.R_earth, d.R2 * 695700 / 6371, rtol=1e-7)
        np.testing.assert_allclose(
            d.peak_phys, d.peak_small + d.finite_delta, atol=0.0001
        )
        np.testing.assert_allclose(
            d.peak_phys, d.peak_transparent + d.occult_delta, atol=0.0001
        )
        if mod in ["joint", "forecast"]:
            for p in ["M2", "R_earth", "R1", "peak_phys", "T2", "depth_occ"]:
                np.testing.assert_allclose(
                    d[p].quantile([0.16, 0.5, 0.84]),
                    table.loc[(mod, p), ["p16", "p50", "p84"]].astype(float),
                    rtol=1e-6,
                )
    pred = pd.read_csv(home / "activity/paired.csv")
    np.testing.assert_allclose(
        pred.loc[pred.channel == "pixel", "measured"],
        [1683.33822, 1546.05674],
        rtol=1e-6,
    )
    assert (
        abs(
            pred.prediction.iloc[0]
            - pd.read_csv(home / "activity/bridge_forecast_finite.csv").window_50.iloc[
                0
            ]
        )
        < 1
    )
    assert pd.read_csv(r / "integration.csv")["max"].iloc[2] < 2.0
    for p in ["R_block", "M_lens"]:
        tab = pd.read_csv(r / (p + ".csv"))
        assert np.all(np.diff(tab.cdf) >= 0) and abs(tab.cdf.iloc[-1] - 1) < 1e-8
    print(
        "Mass functions, radius units, peak decomposition, integration, scans, and matched windows verified."
    )


if __name__ == "__main__":
    check()
