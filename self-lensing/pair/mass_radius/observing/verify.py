"""Check the December 2026 frozen planning products, offline. Run without -O."""

import sys, subprocess
import numpy as np
import pandas as pd
from scipy.special import ndtri
from windows import base, out, geo, utc, bjd
from calendar_cn import file, build


def table(name):
    return pd.read_csv(out / (name + ".csv"))


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    for folder in ["instrument", "tianyu"]:
        subprocess.run([sys.executable, "check.py"], cwd=base / folder, check=True)
    queries = pd.read_csv(base / "archive/queries.csv").set_index("archive")
    assert queries.loc[["euro", "hst5"], "rows"].sum() == 0
    assert queries.loc[["masth", "swimo", "mastswift"], "min_outside_arcmin"].min() > 11
    a = table("archive_phase")
    assert len(a) == 30 and a.obs_id.nunique() == 5 and a.overlap.sum() == 0
    assert (
        a.groupby(["model", "band"]).size() == 5
    ).all() and a.closest_draw_h.min() > 34.5
    assert abs(a.query('model=="native"').dt50_h.abs().min() - 36.7706) < 0.0001
    f, b = table("front"), table("back")
    assert len(f) == len(b) == 71
    assert f.priority.value_counts().to_dict() == dict(
        full=3, pulse_only=4, part=7, none=57
    )
    assert b.priority.value_counts().to_dict() == dict(
        preferred=26, solar_exclusion=25, possible=14, moon_review=6
    )
    for d in [f, b]:
        assert np.all(np.diff(d.cycle) == 1)
        assert np.all(d.mid_cst.between(d.mid025_cst, d.mid975_cst))
        assert np.all(
            (
                pd.to_datetime(d.mid_cst)
                - pd.to_datetime(d.mid_utc)
                - pd.Timedelta(hours=8)
            )
            .dt.total_seconds()
            .abs()
            <= 31
        )
    assert (
        np.max(abs(bjd(utc(b.btjd_tdb.to_numpy(), geo) - 2400000.5) - b.btjd_tdb))
        < 2.0e-8
    )
    assert np.all(b.mid_utc.between(b.safe_total_start_utc, b.safe_total_end_utc))
    assert file.read_bytes() == build().to_csv(index=False).encode("utf-8-sig")
    h = table("hst_trials")
    assert h.n.sum() == 2880000 and len(h) == 144
    assert np.all(h.power5 <= h.power3) and np.all(h.power3 <= h.usable)
    t = table("hst_precision").query('mode=="fixed_depth"')
    assert np.allclose(t.sigma95_5, t.gap / (5 + ndtri(0.95)))
    u = (
        table("origin")
        .query('mode=="posterior" and step==.002 and band=="both" and sigF==.0165')
        .set_index("blocked")
    )
    assert u.loc["1", "balanced_acc"] < 0.52 and u.loc["uniform", "balanced_acc"] > 0.96
    j = table("combined")
    assert np.all(j.power5 <= j.power3)
    x = j.query('band=="both" and n_F150LP==3 and n_F225W==3 and schedule=="late"')
    assert np.allclose(x.query('mode=="fixedR"').power3, 0.954, atol=0.002)
    assert np.allclose(x.query('mode=="posterior"').power3, 0.938, atol=0.003)
    assert table("stability").balanced_acc.max() < 0.89
    print(
        "PASS: archive, 142 events, time conversion, exposure coverage, depths, power and two-grid combined forecasts"
    )


if __name__ == "__main__":
    main()
