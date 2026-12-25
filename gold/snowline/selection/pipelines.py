"""Observed OpenOrbit and Gaia DR4 NSS overlap and period sensitivity.

Catalogue flags for real systems are measured. The released candidate union
cannot count joint non-detections, which are enumerated separately in HipDR4.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import GROUPS, BANDS, OUTPUT, INPUT, checked, write, band, groups, require
from frames import raw, DEFAULT_ARCHIVE
from peaks import density
from scaling import point, sample, WIDTH


def selections():
    d, _ = raw(DEFAULT_ARCHIVE)
    d = d[d.M1.between(0.6, 1.4) & d.d.le(500)].sort_index().copy()
    d["oo"] = d.o_ok & d.om.ge(5) & d.om.lt(20)
    d["ns"] = d.n_ok & d.nm.ge(5) & d.nm.lt(20)
    d["zero"] = d.oo & d.o_flag_bits.eq(0)
    d["oo_keep4"] = d.oo & d.o_flag_bits.isin([0, 4])
    d["group"] = groups(d.M1)
    d["oo_band"] = band(d.o_P, d.M1, d.om)
    d["ns_band"] = band(d.n_P, d.M1, d.nm)
    a = d[d.clean]
    require(
        (int(d.oo.sum()), int(d.ns.sum()), int((d.oo & d.ns).sum())) == (3017, 2400, 1219),
        "Candidate baseline cut mismatch",
    )
    require(
        (int(a.oo.sum()), int(a.ns.sum()), int((a.zero & a.ns).sum())) == (1125, 839, 372),
        "Screened baseline cut mismatch",
    )
    return d


def census(d):
    hip = checked("real")
    aux = pd.read_csv(INPUT / "hip_aux.tsv", sep="\t")
    hip = hip.merge(aux[["source_id", "nss_ast_orbit"]], on="source_id", validate="one_to_one")
    rows = []
    for group in ("all", *GROUPS):
        s = d if group == "all" else d[d.group.eq(group)]
        h = hip if group == "all" else hip[hip.group.eq(group)]
        for cut, oo, nss, real in [
            ("union", s.oo, s.ns, False),
            ("clean", s.oo & s.clean, s.ns & s.clean, False),
            ("clean_zero_oo", s.zero & s.clean, s.ns & s.clean, False),
            ("hip_all_mass", h.admitted, h.nss_ast_orbit, True),
        ]:
            both = int((oo & nss).sum())
            n = int((oo | nss).sum())
            rows.append(
                dict(
                    group=group,
                    selection=cut,
                    eligible=len(h) if real else np.nan,
                    union=n,
                    oo=int(oo.sum()),
                    nss=int(nss.sum()),
                    both=both,
                    agree=int((oo & nss & s.sagree).sum()) if not real else np.nan,
                    oo_only=int((oo & ~nss).sum()),
                    nss_only=int((~oo & nss).sum()),
                    neither=len(h) - n if real else np.nan,
                )
            )
    return rows


def sample_fit(a, key):
    oo = key == "OO"
    return pd.DataFrame(
        dict(
            source_id=a.index,
            host_msun=a.M1,
            mass_mj=a.om if oo else a.nm,
            days=a.o_P if oo else a.n_P,
            group=a.group,
            sky=a.index.to_numpy() >> 59,
            band=a.oo_band if oo else a.ns_band,
        )
    ).reset_index(drop=True)


def trends(d, rep):
    """Same smoothing, exponent and host resampling rule for all observed branches."""
    s = d[d.clean].copy()
    both = s.zero & s.ns
    cases = [
        ("zero", "OO", s.zero),
        ("screened", "OO", s.oo),
        ("screened", "NSS", s.ns),
        ("keep4", "OO", s.oo_keep4),
        ("flag4_only", "OO", s.oo & s.o_flag_bits.eq(4)),
        ("shared", "OO", both),
        ("shared", "NSS", both),
        ("agree", "OO", both & s.sagree),
        ("agree", "NSS", both & s.sagree),
        ("oo_no_nss", "OO", s.zero & ~s.ns),
        ("nss_no_oo", "NSS", s.ns & ~s.oo),
    ]
    tables, by_group = [], []
    for j, (label, name, k) in enumerate(cases):
        x = sample_fit(s[k], name)
        ab, val = point(x)
        # On a shared set, use the same resampling indices for the two pipelines.
        seed = {"shared": 5, "agree": 7}.get(label, j)
        a = sample(x, ab, WIDTH, np.random.default_rng([26122360, seed]), rep)
        row = dict(
            selection=label,
            pipeline=name,
            n=len(x),
            alpha=ab[0],
            centre_au=10 ** ab[1],
            score=val,
            replicates=rep,
            alpha_lo=np.quantile(a[:, 0], 0.025),
            alpha_hi=np.quantile(a[:, 0], 0.975),
        )
        for group in GROUPS:
            b = x[x.group.eq(group)]
            require(len(b) > 0 and b.days.gt(0).all(), "Invalid fitted periods")
            p, z = density(b.days.to_numpy(), np.ones(len(b)))
            mode = p[z.argmax()]
            row[group] = mode
            counts = {label: int(b.band.eq(label).sum()) for label in BANDS}
            by_group.append(
                dict(
                    selection=label,
                    pipeline=name,
                    group=group,
                    n=len(b),
                    mode=mode,
                    median=b.days.median(),
                    **counts,
                )
            )
        row["ratio"] = row["high"] / row["low"]
        tables.append(row)
    return tables, by_group


def changes(d):
    rows = []
    masks = []
    s = d[d.clean]
    for group in ["all", *GROUPS]:
        a = s if group == "all" else s[s.group.eq(group)]
        for key, q in [
            ("both", a[a.oo & a.ns]),
            ("zero_both", a[a.zero & a.ns]),
            ("zero_agree", a[a.zero & a.ns & a.sagree]),
        ]:
            days = np.abs(q.n_P / q.o_P - 1.0)
            rows.append(
                dict(
                    selection=key,
                    group=group,
                    n=len(q),
                    agree=int(q.sagree.sum()),
                    period_5=int(days.le(0.05).sum()),
                    period_20=int(days.gt(0.20).sum()),
                    median_error=days.median(),
                    band_changed=int(q.oo_band.ne(q.ns_band).sum()),
                    oo_centre=int(q.oo_band.eq("centre").sum()),
                    nss_centre=int(q.ns_band.eq("centre").sum()),
                    gained=int((q.ns_band.eq("centre") & q.oo_band.ne("centre")).sum()),
                    lost=int((q.oo_band.eq("centre") & q.ns_band.ne("centre")).sum()),
                )
            )
        for b in ["all", *BANDS]:
            z = a[a.oo] if b == "all" else a[a.oo & a.oo_band.eq(b)]
            flags = z.o_flag_bits.astype(int)
            masks.append(
                dict(
                    group=group,
                    band=b,
                    n=len(z),
                    zero=int(flags.eq(0).sum()),
                    bit4_any=int((flags & 4).ne(0).sum()),
                    only4=int(flags.eq(4).sum()),
                    other=int((~flags.isin([0, 4])).sum()),
                    nss=int(z.ns.sum()),
                    nss_zero=int((z.ns & z.zero).sum()),
                )
            )
    return rows, masks


def funnel(d):
    rows = []
    stages = [
        ("OO", "mass_only", d.om.ge(5) & d.om.lt(20)),
        ("OO", "quality", d.oo),
        ("OO", "clean", d.oo & d.clean),
        ("OO", "zero", d.zero & d.clean),
        ("NSS", "mass_only", d.nm.ge(5) & d.nm.lt(20)),
        ("NSS", "quality", d.ns),
        ("NSS", "clean", d.ns & d.clean),
    ]
    for name, stage, use in stages:
        for group in ("all", *GROUPS):
            k = use if group == "all" else use & d.group.eq(group)
            s = d[k]
            b = s.oo_band if name == "OO" else s.ns_band
            p = s.o_P if name == "OO" else s.n_P
            require(b.isin(BANDS).all(), "Missing period for an archived mass")
            rows.append(
                dict(
                    pipeline=name,
                    stage=stage,
                    group=group,
                    n=len(b),
                    max_days=p.max(),
                    long_days=int(p.gt(2100).sum()),
                    **{a: int(b.eq(a).sum()) for a in BANDS},
                )
            )
    return rows


def run(out, rep):
    d = selections()
    write(census(d), "pipeline_overlap", out)
    write(funnel(d), "pipeline_funnel", out)
    a, b = changes(d)
    write(a, "pipeline_changes", out)
    write(b, "observed_warnings", out)
    a, b = trends(d, rep)
    write(a, "pipeline_scaling", out)
    write(b, "pipeline_peaks", out)
    print(
        pd.DataFrame(a)[
            ["selection", "pipeline", "n", "alpha", "alpha_lo", "alpha_hi", "ratio"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rep", type=int, default=2048)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    run(args.out, args.rep)
