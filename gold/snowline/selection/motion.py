"""Quantify numerical sensitivity of actual recovery decisions to adding linear motion."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import OUTPUT, GROUPS, band, groups, require, write
from dr4_epochs import DIRECT
from direct import frame
from native import K, unpack
from precision import columns, formal_error
from volume import VOLUME
from volume_native import BATCH

KEYS = ["star", "block", "trial", "noise"]
SUMMARY = ["bits", "period_days", "selected", "accurate", "admitted", "significance", "analytic"]


def annotate(d, name, h, ep):
    stars = h.set_index("star")
    d = d.copy()
    d["selected"] = d.bits.eq(0) & d[name].ge(5.0) & d[name].lt(20.0)
    d["accurate"] = d.selected & (d.period_days / d.true_days - 1.0).abs().le(0.05)
    d["significance"] = d.a0_mas / d.sigma_a0_mas
    d["analytic"] = np.nan
    for i, r in d.loc[d.selected & ~d.template & d.n_clipped.eq(0)].groupby("star"):
        s = stars.loc[i]
        a = ep.get_group(s.source_id)
        t, psi, pf, err = (a[k].to_numpy() for k in ("t", "psi", "pf", "error"))
        require(len(a) == s.n, "Changed transit count")
        for item in r.itertuples():
            th, _ = unpack(item.solution)
            j = columns(t, psi, pf, th, True)
            val, _ = formal_error(j, th, err * s.k, item.reduced_chi2_orbit * (s.n - 12))
            d.at[item.Index, "analytic"] = val
    return d


def paired(tag, base=None, alt=None):
    folder, profile, tags = (
        (DIRECT, "target", ("target",)) if tag == "target" else (VOLUME, "field", BATCH)
    )
    h = pd.concat([frame(k, folder) for k in tags], ignore_index=True)
    h = h[h.n >= 13].copy()
    if profile == "target":
        h["weight"] = 1.0
    if base is not None and alt is not None:
        h = h[h.star.isin(alt.star)]
    if base is None:
        base = pd.read_parquet(
            folder / (profile + ".parquet"),
            filters=[("block", "=", 0), ("trial", "<", K), ("injected", "=", True)],
        )
    if alt is None:
        alt = pd.read_parquet(folder / "motion.parquet")
    ep = pd.concat(
        [pd.read_parquet(folder / (k + "_epochs.parquet")) for k in tags], ignore_index=True
    ).groupby("source_id")
    a = base[base.star.isin(h.star)].reset_index(drop=True)
    b = alt.reset_index(drop=True)
    both = []
    for data in (a, b):
        require(
            data.block.eq(0).all()
            and data.trial.lt(K).all()
            and data.bits.ge(0).equals(data.admitted),
            "Bad matched trials",
        )
        require(
            len(data) == len(h) * 2 * K and set(data.star) == set(h.star), "Partial paired data"
        )
        both.append(annotate(data, "archive_mj" if profile == "target" else "fit_mj", h, ep))
    a, b = both
    keep = ["true_days", "true_mj", "true_e"]
    u = a[KEYS + SUMMARY + keep + ["area"]].merge(
        b[KEYS + SUMMARY + keep + ["pmra", "pmdec", "rank", "max_change"]],
        on=KEYS,
        validate="one_to_one",
        suffixes=("", "_moved"),
    )
    require(len(u) == len(b) and u["rank"].eq(5).all(), "Unpaired or unidentified proper motion")
    for k in keep:
        np.testing.assert_allclose(u[k], u.pop(k + "_moved"), rtol=1.0e-12)
    u = u.merge(h[["star", "source_id", "host_msun", "weight"]], on="star", validate="many_to_one")
    u["case"] = tag
    u["group"] = groups(u.host_msun)
    u["true_band"] = band(u.true_days, u.host_msun, u.true_mj)
    u["motion"] = np.hypot(u.pmra, u.pmdec)
    u["weight"] *= u.area
    u["d_period"] = (u.period_days_moved / u.period_days - 1.0).abs()
    u["changed"] = (
        u.bits.ne(u.bits_moved) | u.selected.ne(u.selected_moved) | u.accurate.ne(u.accurate_moved)
    )
    return u


def summarize(u):
    w = u.weight
    b = u.selected & u.selected_moved
    s = u.d_period[b]
    row = dict(
        stars=u.star.nunique(),
        trials=len(u),
        masks_changed=u.bits.ne(u.bits_moved).sum(),
        admitted_changed=u.admitted.ne(u.admitted_moved).sum(),
        changed=u.changed.sum(),
        both_selected=b.sum(),
        period_max=s.max(),
        period_changed=s.gt(0.05).sum(),
    )
    for flag in ("selected", "accurate"):
        old, new = u[flag], u[flag + "_moved"]
        row.update(
            {
                flag: old.sum(),
                flag + "_moved": new.sum(),
                flag + "_lost": (old & ~new).sum(),
                flag + "_gained": (new & ~old).sum(),
                "p_" + flag: np.average(old, weights=w),
                "p_" + flag + "_moved": np.average(new, weights=w),
            }
        )
    for key in ("", "_moved"):
        y = u["analytic" + key]
        delta = (u["significance" + key] / y - 1.0).abs()
        row.update(
            {
                "tested" + key: y.notna().sum(),
                "below_threshold" + key: y.le(5.0).sum(),
                "beyond_one_percent" + key: delta.gt(0.01).sum(),
            }
        )
    return row


def run(dest):
    rows = []
    full = pd.concat([paired(case) for case in ("target", "survey")], ignore_index=True)
    for (tag, noise), z in full.groupby(["case", "noise"]):
        for group in ("all", *GROUPS):
            x = z if group == "all" else z[z.group == group]
            for name, q in (
                ("all", x),
                ("centre", x[x.true_band == "centre"]),
                ("outer", x[x.true_band == "outer"]),
                ("fast", x[x.motion >= 100.0]),
                ("slow", x[x.motion < 100.0]),
            ):
                if not len(q):
                    continue
                rows.append(
                    dict(case=tag, noise=noise, group=group, selection=name, **summarize(q))
                )
    write(rows, "motion_recovery", dest)
    write(full, "motion_pairs", dest)
    print(pd.DataFrame(rows).query("group=='all' and selection=='all'").T.to_string(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    run(args.out)
