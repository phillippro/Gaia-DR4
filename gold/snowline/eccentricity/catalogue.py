"""Read the immutable Snowline snapshot and perform source-level comparisons."""
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "recovery"))
from analyze import ARCHIVE, classify, require, verify  # noqa: E402

EXAMPLES = "75aea2d32e9481e0a4c681abd5cff1169f8e90aeccc28598caa2b5d870d5e8f2"
DEFAULT_ARCHIVE = HERE.parent / "Snowline_OpenOrbit_repro.zip"
PRIMARY = [("0.8-4", .8, 4), ("4-10", 4, 10), ("10-23", 10, 23)]
BINS = [*PRIMARY, ("10-13", 10, 13), ("13-23", 13, 23), ("2-8", 2, 8), ("0.8-23", .8, 23)]


def mass_bin(m):
    return np.select([(m >= a) & (m < b) for _, a, b in PRIMARY],
                     [name for name, _, _ in PRIMARY], default="outside")


def window(e):
    # Eccentricity only. These labels are not posterior population assignments.
    return np.select([e.between(.075, .325), e.between(.405, .655), e.notna()],
                     ["low", "high", "other"], default="missing")


def raw(archive):
    verify(archive, ARCHIVE)
    with zipfile.ZipFile(archive) as z:
        d = pd.read_parquet(io.BytesIO(z.read("OpenOrbit_DR4_NSS/candidates.parquet")))
        g = pd.read_csv(z.open("Gaia_GOLD_snowline_data.csv"), dtype={"source_id": "int64"},
                        index_col="source_id")
    for obj, n in [(d, 109140), (g, 1800)]:
        require(obj.index.name == "source_id" and obj.index.dtype == "int64" and
                obj.index.is_unique and len(obj) == n, "Wrong source list or ID precision")
    return d, g


def select(d, g):
    """Inherited quality filters. Keep flagged hosts only for the warning audit."""
    keep = d.o_ok & d.M1.between(.6, 1.4) & (d.d <= 500) & (d.om >= .8) & (d.om < 23)
    s = d.loc[keep & d.clean].copy().sort_index()
    require(len(s) == 1583 and keep.sum() == 4116, "Screened count changed")
    s = s.rename(columns={"om": "mass_mj", "M1": "host_msun", "d": "distance_pc",
                          "o_e": "e", "o_P": "days", "o_flag_bits": "flag_bits",
                          "nm": "nss_mass_mj", "n_P": "nss_days", "n_e": "nss_e"})
    require(s.e.between(0, 1).all() and s.days.gt(0).all() and s.distance_pc.gt(0).all(),
            "Invalid screened orbit")
    s["flag_bits"] = s.flag_bits.astype(int)
    s["bit4"] = (s.flag_bits & 4) != 0
    s["sky"] = s.index // (1 << 59)
    s["in_gold"] = s.index.isin(g.index)
    s["gold_mj"] = g.m2_dark_mjup.reindex(s.index)
    s["gold_days"] = g.period_days.reindex(s.index)
    s["gold_bin"] = np.where(s.in_gold, mass_bin(s.gold_mj), "absent")
    s["nss_selected"] = s.n_ok & (s.nss_mass_mj >= .8) & (s.nss_mass_mj < 23)
    s["pair"] = s.nss_selected & s.sagree
    s["mass_bin"] = mass_bin(s.mass_mj)
    s["q"] = s.mass_mj / (1047.35 * s.host_msun)
    s["mass_above"] = s.mass_mj >= 3.7
    s["ratio_above"] = s.q >= .0044
    s["window"] = window(s.e)
    s["nss_window"] = window(s.nss_e)
    s["common_domain"] = (s.distance_pc <= 200) & (s.host_msun <= 1) & s.days.between(300, 3000)
    s = classify(s.reset_index())
    zero = s.flag_bits.eq(0)
    require(zero.sum() == 638 and (s.in_gold & zero).sum() == 298 and
            s.loc[zero, "sky"].nunique() == 12 and s.loc[zero, "pair"].sum() == 426,
            "Unexpected main sample")
    cols = ("source_id sky in_gold host_msun distance_pc mass_mj q days e flag_bits bit4 a_au "
            "host_bin mass_bin linear period radius membership window mass_above ratio_above "
            "common_domain gold_mj gold_days gold_bin hasn nss_selected sagree pair "
            "nss_mass_mj nss_days nss_e nss_window").split()
    return s[cols]


def gold_audit(d, g, s):
    """Report absence from the extract separately from analysis cuts."""
    w = g[["m2_dark_mjup", "period_days"]].rename(columns={
        "m2_dark_mjup": "gold_mj", "period_days": "gold_days"}).copy()
    w["gold_bin"] = mass_bin(w.gold_mj)
    w["in_union"] = w.index.isin(d.index)
    w = w.join(d[["om", "o_P", "o_e", "o_flag_bits"]].rename(columns={
        "om": "oo_mj", "o_P": "oo_days", "o_e": "oo_e", "o_flag_bits": "flag_bits"}))
    w["oo_in_extract"] = w.oo_days.notna()
    w["oo_bin"] = np.where(w.oo_in_extract, mass_bin(w.oo_mj), "missing")
    w["screened"] = w.index.isin(s.source_id)
    w["included"] = w.screened & w.flag_bits.eq(0)
    w["period_ratio"] = w.oo_days / w.gold_days
    path = HERE / "inputs/table8_examples.tsv"
    verify(path, EXAMPLES)
    examples = pd.read_csv(path, sep="\t", index_col="source_id", dtype={"source_id": "int64"})
    require(examples.index.is_unique and len(examples) == 10 and examples.index.isin(w.index).all(),
            "Printed Table 8 example mismatch")
    examples = examples.join(w)
    examples["delta_e_oo_minus_mode"] = examples.oo_e - examples.paper_mode_e
    return {"gold_audit": w.reset_index(), "table8_audit": examples.reset_index()}


def samples(s):
    z = s[s.flag_bits.eq(0)]
    yield "unflagged", z
    yield "outside", z[~z.in_gold]
    yield "overlap", z[z.in_gold]
    yield "common", z[z.common_domain]
    yield "common_outside", z[z.common_domain & ~z.in_gold]
    yield "nss_agree", z[z.pair]
    yield "nss_e", z[z.pair].assign(e=lambda x: x.nss_e, window=lambda x: x.nss_window)


def nss_stability(z):
    """Keep the same OO mass bin, sky position and normalizations for both solutions."""
    m = z[z.pair].copy()
    require(m.nss_e.notna().all(), "Missing NSS eccentricity")
    m["delta_e"] = m.nss_e - m.e
    m["different_window"] = m.window != m.nss_window
    m["flip"] = m.different_window & m.window.ne("other") & m.nss_window.ne("other")
    rows, matrix = [], []
    for sample, x in [("unflagged", m), ("outside", m[~m.in_gold]), ("overlap", m[m.in_gold])]:
        for label, low, high in BINS:
            a = x[(x.mass_mj >= low) & (x.mass_mj < high)]
            rows.append(dict(sample=sample, mass=label, n=len(a), mean_oo=a.e.mean(),
                             mean_nss=a.nss_e.mean(), median_abs_diff=a.delta_e.abs().median(),
                             diff_gt_01=a.delta_e.abs().gt(.1).sum(), changed=a.different_window.sum(),
                             flipped=a.flip.sum(), mass_moved=(mass_bin(a.nss_mass_mj) != a.mass_bin).sum()))
            for i in ("low", "high", "other"):
                for j in ("low", "high", "other"):
                    matrix.append((sample, label, i, j, (a.window.eq(i) & a.nss_window.eq(j)).sum()))
    return {"nss_stability": pd.DataFrame(rows),
            "nss_windows": pd.DataFrame(matrix, columns=["sample", "mass", "oo_window", "nss_window", "n"])}


def transitions(z):
    """Where the two approximate transition coordinates give different sides."""
    t = z.loc[z.mass_above != z.ratio_above].copy()
    t["nss_q"] = t.nss_mass_mj / (1047.35 * t.host_msun)
    t["nss_same_sides"] = (t.pair & (t.mass_above == (t.nss_mass_mj >= 3.7)) &
                           (t.ratio_above == (t.nss_q >= .0044)))
    t["delta_e_abs"] = (t.nss_e - t.e).abs()
    t["min_fractional_margin"] = np.minimum(abs(t.mass_mj/3.7-1), abs(t.q/.0044-1))
    order = ["nss_same_sides", "min_fractional_margin", "source_id"]
    return t.sort_values(order, ascending=[False, False, True]).reset_index(drop=True)
