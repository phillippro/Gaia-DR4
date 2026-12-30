"""Offline checks of the tables for the 2026-12-30 follow-up note."""

from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent


def read(f):
    return pd.read_csv(D / (f + ".csv"))


def main():
    for name in ("ground/verify.py", "tianyu/check.py"):
        subprocess.run([sys.executable, str(D / name)], check=True)
    calendar = read("Gaia_SL_Followup_2027_2029")
    assert len(calendar) == 52 and calendar.start_UTC.is_monotonic_increasing
    for stem in ("start", "end", "midpoint_RV"):
        dt = (
            pd.to_datetime(calendar[stem + "_Beijing"])
            - pd.to_datetime(calendar[stem + "_UTC"])
        ).dropna()
        assert len(dt) == (6 if stem == "midpoint_RV" else 52)
        assert (dt == pd.Timedelta(hours=8)).all()
    span = pd.to_datetime(calendar.end_UTC) - pd.to_datetime(calendar.start_UTC)
    assert (span.dt.total_seconds() >= calendar.requested_minutes * 60).all()
    south = read("south/southern")
    assert (south.min_alt >= 30).all() and (south.max_sun <= -15).all()
    assert south.iloc[0].p_block_given_B1 == 1523 / 1600
    null = read("south/power").query("model=='peak_0'")
    assert len(null) and np.allclose(null.p_positive, 0.01)
    v = read("ngts/visibility")
    assert (
        (v.p_both_baselines <= v.p_full)
        & (v.p_full <= v.p_center)
        & (v.p_center <= v.p_any)
    ).all()
    g = v.query("alt_cut==30 and sun_cut==-15").set_index("cycle")
    assert g.loc[47, "p_center"] == 1563 / 1600 and g.loc[68, "p_full"] == 1373 / 1600
    assert g.loc[89, "p_both_baselines"] == 1574 / 1600
    power = read("ngts/power")
    assert len(power) == 144
    assert power.filter(like="p_positive_").apply(lambda c: c.between(0, 1)).all().all()
    a = calendar[calendar.site == "NGTS Paranal"]
    assert len(a) == 9
    np.testing.assert_allclose(
        a.probability,
        g.reset_index()
        .set_index("start_UTC")
        .loc[a.start_UTC.str.slice(stop=16), "p_both_baselines"],
    )
    b = read("ngts_archive/coverage")
    assert len(b) == 4 and b.n_within_3deg.sum() == 0
    uv = read("archives/uv").query("band=='nd' and dist_as==0")
    np.testing.assert_allclose(uv.frac, [0.2460348, 0.13472713], atol=1e-6)
    counts = read("archives/nuv_stamps").groupby("visit").photons.sum()
    np.testing.assert_array_equal(counts, uv.counts_box)
    trials = read("rv/trials")
    assert len(trials) == 192 and trials.p_last_step_gt01.max() == 0
    r = trials.query(
        "plan=='robust_6' and cycle==347 and truth=='cross_TESS' and noise_kms==0.5"
    ).iloc[0]
    np.testing.assert_allclose([r.abs68_min, r.p30], [15.6375435, 0.943359375])
    assert calendar.center_UTC.notna().sum() == 46
    assert (
        (pd.to_datetime(calendar.center_Beijing) - pd.to_datetime(calendar.center_UTC))
        .dropna()
        .eq(pd.Timedelta(hours=8))
        .all()
    )
    assert (
        (
            calendar.loc[
                calendar.center_UTC.notna(),
                ["dt025_min", "dt16_min", "dt84_min", "dt975_min"],
            ]
            .diff(axis=1)
            .iloc[:, 1:]
            >= 0
        )
        .all()
        .all()
    )
    tab = calendar.query("cycle==68").set_index("site")
    assert tab.loc["TRAPPIST-South", "p_complete_pulse"] == 1486 / 1600
    assert tab.loc["SPECULOOS-South", "p_complete_pulse"] == 1373 / 1600
    for tag in ["TRAPPIST-South", "SPECULOOS-South"]:
        f = read("chile/" + tag)
        assert (f.p_both_baselines <= f.p_full).all() and (f.p_full <= f.p_center).all()
        assert len(read("chile/" + tag + "_power")) == 108
    assert np.isclose(
        read("north/joint").query("sites=='all'").iloc[0].p_ge2, 0.1826691157
    )
    print("Window times, coverage, power, archive tables and RV trials verified.")


if __name__ == "__main__":
    main()
