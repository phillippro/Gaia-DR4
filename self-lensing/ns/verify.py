"""Check consistency of published summaries without contacting any archive."""

from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent


def read(name, folder="results"):
    return pd.read_csv(BASE / folder / (name + ".csv"), dtype={"source_id": str})


def verify():
    systems = read("systems").set_index("source_id", verify_integrity=True)
    solutions = read("solutions")
    assert len(systems) == 845 and len(solutions) == 1215
    assert solutions.m2.between(1.2, 2.5).all()
    assert not solutions.duplicated(["source_id", "origin"]).any()
    assert solutions.origin.value_counts().to_dict() == {
        "OO": 815,
        "NSS": 399,
        "SB1": 1,
    }
    assert (systems.nss_or_sb1 & systems.oo).sum() == 370
    assert (systems.over144 & systems.transition).sum() == 27
    assert systems.over144.sum() == 373
    assert set(solutions.source_id) == set(systems.index)
    gams = read("gams_quality", "gams")
    assert gams.source_id.nunique() == 400 and set(gams.source_id) <= set(systems.index)
    assert systems.active.sum() == 148
    assert systems.active.equals(
        solutions.groupby("source_id").active.max().reindex(systems.index)
    )
    inventory = read("inventory").set_index("source_id", verify_integrity=True)
    assert set(inventory.index) == set(systems.index)
    assert inventory[["raw", "g", "bp", "rp", "triple"]].sum().tolist() == [
        78139,
        77885,
        70650,
        68765,
        67567,
    ]
    assert (inventory.triple <= inventory[["g", "bp", "rp"]].min(axis=1)).all()
    fits = read("epoch_fit").set_index("source_id", verify_integrity=True)
    assert set(fits.index) == set(systems.index)
    assert (fits.n_AL > 0).all() and fits.n_AL.sum() == 72464
    assert ((fits.n_RV > 0).sum(), (fits.n_RV >= 8).sum(), fits.n_RV.sum()) == (
        188,
        150,
        4632,
    )
    assert fits.converged.sum() == 147 and fits.local_ok.sum() == 103
    crossing = fits[fits.p_cross > 0]
    assert len(crossing) == 12 and (crossing.m2_fit < 1.44).all()
    assert (~systems.loc[crossing.index, "active"]).sum() == 2
    assert set(read("joint_scan").source_id) == set(crossing.index)
    events = (
        read("events")
        .query("three_hits>0")
        .drop_duplicates(["source_id", "transit_id"])
    )
    assert len(events) == 1476 and events.source_id.nunique() == 89
    assert events.p_min_family.min() > 0.01
    assert read("flash").hits.tolist() == [8, 10]
    assert read("flash_ccd").flag.eq(128).all()
    runs = read("combined")
    assert runs.source_id.nunique() == 148 and not runs.screen_pass.any()
    assert runs.n_null.eq(3999).sum() == 115
    points = runs.groupby("source_id")[["n_T", "n_sector"]].max()
    assert (
        (points.n_T > 0).sum() == 96
        and points.n_T.sum() == 1005092
        and points.n_sector.sum() == 164
    )
    pairs = read("paired")
    assert (
        pairs.source_id.nunique() == 86
        and not pairs.duplicated(["source_id", "mode"]).any()
    )
    assert pairs.groupby("source_id").n_inj.nunique().eq(1).all()
    assert pairs.groupby("mode").n_inj.sum().eq(7229).all()
    assert pairs.groupby("mode").rec_phys.sum().to_dict() == {
        "G": 13,
        "T": 45,
        "GT": 77,
    }
    massive = pairs.query("M2>=1.44 and mode=='GT'")
    assert (massive.n_inj.sum(), massive.rec_phys.sum()) == (4912, 1)
    ground = pd.concat([read(n, "ground") for n in ["photometry", "joint_manifest"]])
    assert ground.groupby(["source_id", "survey"]).sha256.nunique().max() == 1
    ground = ground.drop_duplicates(["source_id", "survey"])
    assert ground.source_id.nunique() == 19 and ground.groupby(
        "survey"
    ).n_clean.sum().to_dict() == {"ASAS-SN": 105288, "ZTF": 20923}
    assert set(read("joint_ground", "ground").source_id) == set(crossing.index)
    bs = read("B1_scale", "ground")
    assert bs.q025.iloc[0] > bs.q975.iloc[1:].max()
    windows = read("lenghu")
    np.testing.assert_allclose(
        windows.p_full, windows.n_full / windows.n_draw, atol=1e-8
    )
    assert (windows.p_full <= windows.p_cross + 1e-7).all()
    assert len(windows) == read("visibility").n_hit_nights.sum() == 429
    assert read("catalogue_windows").source_id.nunique() == 49
    nights = read("nights", "tic/results")
    assert len(nights) == 57 and nights.loc[
        nights.p_full_TESS.idxmax(), "start_CST"
    ].startswith("2027-08-17")
    print(
        "Verified 845 sources, epoch counts, crossing trials, controls, injections and observing tables."
    )


if __name__ == "__main__":
    verify()
