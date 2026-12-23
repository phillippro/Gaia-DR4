"""Checks of sample boundaries and the optional offline observational snapshot."""

import argparse
import hashlib

import numpy as np
import pandas as pd

from orbit import C5, C6, TIC, base, duration, samples
from screen import targets
from signals import meantrend, pulse


def verify(snapshot=True):
    d = targets()
    g = pd.read_csv(base / "results/geometry.csv")
    assert np.array_equal(d.source_id, g.source_id)
    assert len(g) == 9763 and g.source_id.nunique() == 5807
    assert np.array_equal(g.origin, d.origin)
    assert not g.duplicated(["source_id", "origin"]).any()
    assert ((g.p_plus <= g.p_cross) | g.p_cross.isna()).all()
    ids = set(pd.read_csv(base / "inputs/ccd_ids.csv").source_id)
    assert ids == set(g.source_id[g.p_plus > 0]) | {C5}
    selected = d.loc[(d.source_id == TIC) & (d.origin == "NSS")]
    m = samples(next(selected.itertuples()), 30000)
    assert sum(m[:, 2] < 1) == 22158
    assert np.isclose(np.median(duration(m)[m[:, 2] < 1]) * 24, 2.09, atol=0.01)
    # At zero impact an instantaneous central exposure has the central excess.
    template = np.array([30, 1100, 0, 0.05, 1000, 1000 * 5 / 6, 0.01, 0])
    assert abs(pulse(template, np.array([0.0]), 4.42 / 86400)[0] - 1000) < 0.001
    assert pulse(template, np.array([0.12]), 200 / 86400)[0] == 0.0
    t = np.linspace(0.1, 12, 120)
    assert np.max(abs(meantrend(t, 0.6, 2.0 + 0.3 * t))) < 1.0e-8
    for sid in [C5, C6]:
        q = pd.read_csv(base / "results/control_events.csv")
        e = q[q.source_id == sid]
        assert len(e) == (9 if sid == C5 else 43) and e.delta_ppm.min() > 0
    if (base / "results/counts.csv").exists():
        out = pd.read_csv(base / "results/counts.csv")
        assert out.parent.sum() == 5807 and out.in_phot.sum() == 1161
        x = pd.read_csv(base / "results/search.csv")
        assert (x.n_inj >= x.rec_phys.fillna(0)).all()
        assert np.allclose(x.p_any, x.n_hit / x.n_valid)
        assert (x.n_hit <= x.n_positive).all()
        assert (x.n_g + x.n_t >= x.n_hit).all()
        assert not x.duplicated(["source_id", "origin"]).any()
        v = pd.read_csv(base / "results/vetting.csv")
        assert v.source_id.nunique() == 1161 and (v.n_temp > 0).sum() == 1249
        assert v.loc[v.inspect, "source_id"].tolist() == [C6]
        assert (
            v.n_inj.sum() == 147124
            and (v.repeat_phys.fillna(0) <= v.n_inj_rep.fillna(0)).all()
        )
        assert (v.stat_pass & ~v.inspect).sum() == 8
        # A rotation of a single visit has limited precision, even with many simulations.
        iso = pd.read_csv(base / "results/single_visit.csv")
        for r in iso[iso["mode"] == "nominal"].itertuples():
            p = v.loc[(v.source_id == r.source_id) & (v.origin == "OO"), "fap"].iloc[0]
            assert p > 0.5 / r.n_visit
        paired = pd.read_csv(base / "results/by_mission.csv")
        assert (paired.groupby("source_id")["mode"].nunique() == 3).all()
        assert (paired.groupby("source_id")["n"].nunique() == 1).all()
        assert (paired.groupby("mode").n.sum() == 100209).all()
    print("Catalogue, conventions, limb darkening and controls verified")
    if snapshot:
        files = pd.read_csv(base / "inputs/snapshot.csv")
        assert len(files) == 2166 and files.path.is_unique
        for r in files.itertuples():
            f = base / r.path
            assert (
                f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest() == r.sha256
            ), f
        print("Verified all", len(files), "snapshot files")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--tables-only", action="store_true")
    verify(not p.parse_args().tables_only)
