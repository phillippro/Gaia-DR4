"""Test the published summary and the analytic exposure integrator."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from power import inject, whiten, RED_SCALE


def checks(root):
    night = pd.read_csv(root / "geometry.csv").set_index("night")
    for col in ["p_full", "p_full_noTESS", "p_full_no56", "p_full_wd"]:
        x = night[col]
        assert abs(x.Aug17 + x.Sep18 - x.both - x.either) < 1e-7
    tab = pd.read_csv(root / "power.csv")
    assert len(tab) == 21
    assert tab.fpr_check.between(0.006, 0.014).all()
    assert tab.fpr_white_assumed_red300.dropna().min() > 0.05
    assert (tab.recovered / tab.n_inj - tab.p_rec_if_full).abs().max() < 1e-7
    assert (tab.p_full * tab.p_rec_if_full - tab.p_rec_and_full).abs().max() < 1e-7
    assert tab.p_rec_if_full.le(tab.p_oracle_if_full + 0.01).all()
    assert tab.delta_snr_med.max() < 0.2
    y = tab.query('white_ppm==2000 and red_ppm==300 and plan=="both"').sort_values(
        "interval_min"
    )
    assert y.p_rec_if_full.is_monotonic_decreasing
    assert y.iloc[0].exp_count == 974
    ts = pd.read_csv(root / "timing.csv")
    assert len(ts) == 12 and ts.fpr_check.between(0.006, 0.014).all()
    assert (ts.n_matched / ts.n_inj - ts.p_rec_if_full).abs().max() < 1e-7
    assert (
        ts.p_rec_if_full * night.loc[ts.plan, "p_full"].values - ts.p_rec_and_full
    ).abs().max() < 1e-7
    assert (
        ts.groupby("plan")
        .p_rec_if_full.apply(lambda v: v.is_monotonic_increasing)
        .all()
    )
    assert (
        ts.p_supported_if_full.dropna() <= ts.loc[ts.plan == "both", "p_rec_if_full"]
    ).all()
    a = pd.read_csv(root / "adaptive.csv")
    assert len(a) == 6 and a.fpr_check.between(0.006, 0.014).all()
    assert a.n_inj.eq(5 * a.n_full).all()
    assert (a.p_full * a.n_rec / a.n_inj - a.p_rec_and_full).abs().max() < 1e-7
    assert (
        a.query("plan=='both'").p_supported_and_full
        <= a.query("plan=='both'").p_rec_and_full
    ).all()
    # Direct quadrature and sample whitening checks.
    t = np.arange(-90, 91)
    f = np.c_[t - 0.5, t + 0.5]
    b, u, pk = 0.821, 0.67, 877.0
    actual = inject(
        np.array([0]),
        f,
        np.array([77.45]),
        np.array([b]),
        np.array([u]),
        np.array([pk]),
    )[0]
    m = t[:, None] + (np.arange(10000) + 0.5) / 10000 - 0.5
    mu = np.sqrt(np.maximum(0.0, (1.0 - b * b) * (1.0 - (m * 2 / 77.45) ** 2)))
    raw = pk * (1 - u + u * mu) / (1 - u + u * np.sqrt(1 - b * b)) * (mu > 0)
    np.testing.assert_allclose(raw.mean(1), actual, atol=0.001)
    W = whiten(t, 2000.0, 300.0)
    K = 2000.0**2 * np.eye(len(t)) + 300.0**2 * np.exp(
        -abs(t[:, None] - t[None, :]) / RED_SCALE
    )
    R = W.T @ K @ W
    np.testing.assert_allclose(R @ R, R, atol=1e-11)
    np.testing.assert_allclose(np.stack([t, np.ones_like(t)]) @ W, 0.0, atol=1e-11)
    print("Tianyu summary, calendar, normalization and integration verified.")


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument(
        "root", type=Path, default=Path(__file__).resolve().parent, nargs="?"
    )
    checks(arg.parse_args().root)
