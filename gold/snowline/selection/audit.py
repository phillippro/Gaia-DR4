"""Observed censuses, paired controls, recovered-bin transfers and refit validation."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

from native import HERE, INPUT, PILOT, MJ
from frames import candidates, require

OUTPUT = HERE / "results"
GROUPS = ("low", "mid", "high")
BANDS = ("below", "inner", "centre", "outer", "above")
EDGE = np.array([-0.225, -0.075, 0.075, 0.225])
P0 = 365.25 * 2.7 ** 1.5
COUNTS = np.array([210, 163, 88])


def write(table, name, dest=OUTPUT):
    dest.mkdir(parents=True, exist_ok=True)
    if isinstance(table, list):
        table = pd.DataFrame(table)
    table.to_csv(dest / (name + ".tsv"), index=False, sep="\t", float_format="%.12g")


def groups(m):
    return np.array(GROUPS)[np.searchsorted([0.8, 1.0], m, side="right")]


def log_radius(days, host, comp):
    with np.errstate(divide="ignore", invalid="ignore"):
        return (2 * np.log10(days / P0) + np.log10(host + comp / MJ)) / 3


def band(days, host, comp):
    x = log_radius(days, host, comp) - np.log10(host)
    return np.where(
        np.isfinite(x), np.array(BANDS)[np.searchsorted(EDGE, x, side="right")], "missing"
    )


def frame(proxy=False):
    h = pd.read_csv(
        INPUT / "hosts.tsv", sep="\t", float_precision="round_trip", dtype={"region": str}
    )
    if not proxy:
        # Replace nearby schedules with measured DR4 products and add the second field sample.
        frames = [h[h.design.eq("hip")].assign(sample="hip")]
        for name in ("field", "target", "validation"):
            frames.append(
                pd.read_csv(
                    INPUT / "dr4" / (name + "_hosts.tsv"),
                    sep="\t",
                    float_precision="round_trip",
                    dtype={"region": str},
                )
            )
        h = pd.concat(frames, ignore_index=True).sort_values("star").reset_index(drop=True)
        require(
            len(h) == 2924 and h.donor_id.eq(h.source_id).all(), "Missing direct observing frame"
        )
        require(np.array_equal(h.star, np.arange(len(h))), "Incorrect star index")
    h["group"] = groups(h.host_msun)
    h["sensitivity"] = (
        1000 / h.distance_pc * h.host_msun ** (-2 / 3) * np.sqrt(h.n) / h.median_sigma_mas
    )
    require(h.star.is_unique and not h.duplicated(["source_id", "design"]).any(), "Duplicate host")
    return h


def observed():
    x = candidates()
    x["group"] = groups(x.host_msun)
    x["fit_band"] = band(x.days, x.host_msun, x.mass_mj)
    x = x.merge(
        frame().query("design=='target'")[["source_id", "sensitivity", "star", "donor_id"]],
        on="source_id",
        validate="one_to_one",
    )
    require(len(x) == COUNTS.sum() and (x.fit_band == "centre").sum() == 256, "Candidate mismatch")
    require(
        np.array_equal(x.groupby("group").size().reindex(GROUPS), COUNTS), "Candidate bins changed"
    )
    return x


def fit_path(profile, directory=INPUT, proxy=False):
    direct = profile in ("target", "field", "twins", "matched_replay") and not proxy
    path = directory / "dr4" if direct and directory == INPUT else directory
    return path / (("replay" if profile == "matched_replay" else profile) + ".parquet")


def checked(profile, directory=INPUT, partial=False, proxy=False, mass="archive"):
    r = pd.read_parquet(fit_path(profile, directory, proxy))
    h = frame(proxy=proxy or profile == "replay")
    if "archive_mj" in r:
        r["native_mj"] = r.fit_mj
        if mass == "archive":
            r["fit_mj"] = r.archive_mj.where(r.admitted, r.native_mj)
        elif mass != "corrected":
            raise ValueError("Unknown mass convention")
    a = r.merge(h, on="star", how="left", validate="many_to_one")
    expect = {"real": "hip", "replay": "field", "matched_replay": "field", "twins": "target"}.get(
        profile, profile
    )
    require(a.design.eq(expect).all() and a.star.notna().all(), "Wrong observing frame")
    require(
        a.bits.ge(0).equals(a.admitted) and a.bits.le(63).all(),
        "Warning masks and admissions disagree",
    )
    require(a.loc[a.admitted, "status"].eq("orbital").all(), "Unexpected accepted status")
    require(
        a.loc[a.admitted, "period_days"].gt(0).all() and a.loc[a.admitted, "fit_mj"].gt(0).all(),
        "Missing fit for catalog entry",
    )
    a["flag4"] = a.admitted & (a.bits & 4).ne(0)
    a["zero"] = a.bits.eq(0)
    a["fit_mass"] = a.fit_mj.ge(5) & a.fit_mj.lt(20)
    a["selected"] = a.zero & a.fit_mass
    a["fit_band"] = band(a.period_days, a.host_msun, a.fit_mj)
    a["telescope"] = profile
    if profile == "real":
        require(len(a) == a.star.nunique() == 1164, "Missing real refit")
        return a
    keys = ["star", "block", "trial", "noise"]
    require(not a.duplicated(keys + ["injected"]).any(), "Duplicate solution")
    idx = pd.MultiIndex.from_frame(a.loc[a.injected, keys])
    neg = pd.MultiIndex.from_frame(a.loc[~a.injected, keys])
    require(idx.equals(neg) and a.true_days.notna().equals(a.injected), "Pair mismatch")
    a["err"] = np.abs(a.period_days / a.true_days - 1.0)
    a["hit5"] = a.admitted & a.err.le(0.05)
    a["hit1"] = a.admitted & a.err.le(0.01)
    a["true_mass"] = a.true_mj.ge(5) & a.true_mj.lt(20)
    if profile == "twins":
        primary = a.host_msun / (1.0 + a.q_true ** 4) ** 0.25
        a["true_band"] = band(a.true_days, primary, a.true_mj)
    else:
        a["true_band"] = band(a.true_days, a.host_msun, a.true_mj)
    if profile in ("replay", "matched_replay"):
        if not partial:
            require(
                a.injected.sum() == (11974 if profile == "replay" else 23948)
                and a.star.nunique() == 735,
                "Replay incomplete",
            )
        return a
    require(a.solution.notna().equals(a.admitted), "Missing accepted covariance")
    if not partial:
        require(a.star.nunique() == h.design.eq(expect).sum(), "Missing host")
        require(a.block.min() == 0 and a.block.max() + 1 == a.block.nunique(), "Block gap")
        expected = 24 if profile == "twins" else 32
        require(a.groupby(["noise", "star", "block"]).size().eq(expected).all(), "Incomplete draws")
        if profile != "twins":
            area = a[a.injected].groupby(["noise", "star", "block"]).area.sum()
            require(np.allclose(area, np.log(80) * np.log(25)), "Log-area integration error")
        if not proxy:
            require(set(a.noise) == {"synthetic", "residual"}, "Missing paired background")
            for field in ("true_days", "true_mj", "true_e", "area"):
                require(
                    np.array_equal(
                        a.loc[a.injected & a.noise.eq("synthetic"), field],
                        a.loc[a.injected & a.noise.eq("residual"), field],
                    ),
                    "Mismatched noise pairing",
                )
    return a


def census(dest):
    f = pd.read_csv(INPUT / "field.csv.gz", dtype={"region": str})
    f["group"] = groups(f.m1_msun)
    real = checked("real")
    h = real.merge(
        pd.read_csv(INPUT / "hip_reference.tsv", sep="\t"),
        suffixes=("", "_ref"),
        on="source_id",
        validate="one_to_one",
    )
    h = h.merge(pd.read_csv(INPUT / "hip_aux.tsv", sep="\t"), on="source_id", validate="one_to_one")
    z = h[h.published.eq(1)]
    require(
        h.published.eq(h.admitted).all() and (z.bits == z.flag_bits).all(),
        "Hip admission or warning mismatch",
    )
    rel = np.abs(z.period_days / z.period_days_ref - 1)
    require(rel.max() < 1.0e-5, "Hip periods changed")
    tab = []
    for name, d in [("field", f), ("hip", h)]:
        for group in ["all", *GROUPS]:
            a = d if group == "all" else d[d.group == group]
            m = dict(
                sample=name,
                group=group,
                stars=len(a),
                admitted=int(a.admitted.sum()),
                missed=int((a.admitted == 0).sum()),
                below_triage=int(a.status.eq("below_triage").sum()),
            )
            if name == "hip":
                b = a[a.admitted]
                m.update(
                    zero=int(a.zero.sum()),
                    fit5_20=int(b.fit_mass.sum()),
                    zero5_20=int(a.selected.sum()),
                    nss_ast=int(a.nss_ast_orbit.sum()),
                    both=int((a.nss_ast_orbit & a.admitted).sum()),
                    decision_agree=int((a.published == a.admitted).sum()),
                    mask_agree=int((b.flag_bits == b.bits).sum()),
                    max_relative_period_error=np.abs(b.period_days / b.period_days_ref - 1.0).max(),
                )
            tab.append(m)
    write(tab, "census", dest)
    q = frame()
    summary = []
    for name, x in q.groupby("design"):
        for group in ["all", *GROUPS]:
            a = x if group == "all" else x[x.group == group]
            summary.append(
                dict(
                    design=name,
                    group=group,
                    stars=len(a),
                    cadences=a.donor_id.nunique(),
                    visit_sum=a.n.sum(),
                    requested=a.n_target.sum() or np.nan,
                    matched_visit_count=int((a.n_target == a.n).sum()),
                    median_degrees=a.separation_deg.median(),
                    max_degrees=a.separation_deg.max(),
                    median_n=a.n.median(),
                    median_g=a.g.median(),
                    median_msun=a.host_msun.median(),
                    median_distance=a.distance_pc.median(),
                    median_sig_mas=a.median_sigma_mas.median(),
                    sky_cells=a.sky.nunique(),
                )
            )
    write(summary, "cadences", dest)
    print(
        "Validating the 1164 observed HipDR4 sources",
        len(z),
        "catalog orbits, maximum relative period error",
        rel.max(),
    )


def replay(dest, folder=INPUT, partial=False):
    a = checked("replay", folder, partial)
    p = pd.read_csv(PILOT, dtype={"region": str})
    x = a[a.injected].merge(
        p.rename(columns={"j": "trial"}),
        on=["source_id", "trial"],
        validate="one_to_one",
        suffixes=("", "_original"),
    )
    require(
        len(x) == a.injected.sum()
        and np.allclose(x.true_days, x.days)
        and np.allclose(x.true_mj, x.mass_mj)
        and np.allclose(x.true_e, x.e),
        "Wrong replay",
    )
    require(x.region.eq(x.region_original).all(), "Field label changed")
    x["new_control"] = a.loc[~a.injected, "admitted"].to_numpy()
    x["new_control_selected"] = a.loc[~a.injected, "selected"].to_numpy()
    x["reference_hit"] = x.synthetic_hit.gt(0) & x.synthetic_det.eq(1)
    x["empirical_p5"] = x.empirical_hit.gt(0) & x.empirical_det.eq(1)
    x["det_diff"] = x.admitted.astype(float) - x.synthetic_det
    x["hit_diff"] = x.hit5.astype(float) - x.reference_hit.astype(float)
    x["selected_hit"] = x.selected & x.hit5
    x["fit_on_pass"] = x.admitted & x.fit_mass
    tab = []
    for group in ["all", *GROUPS]:
        b = x if group == "all" else x[x.group == group]
        for label in ["all", *BANDS]:
            r = b if label == "all" else b[b.true_band.eq(label)]
            if not len(r):
                continue
            row = dict(
                group=group,
                band=label,
                trials=len(r),
                stars=r.star.nunique(),
                regions=r.region.nunique(),
                ref_synthetic=int(r.synthetic_det.sum()),
                ref_synthetic_p5=int(r.reference_hit.sum()),
                ref_empirical=int(r.empirical_det.sum()),
                ref_empirical_p5=int(r.empirical_p5.sum()),
                proxy_accepted=int(r.admitted.sum()),
                proxy_p5=int(r.hit5.sum()),
                proxy_both_p5=int((r.hit5 & r.reference_hit).sum()),
                proxy_bit4=int(r.flag4.sum()),
                proxy_pass_fit=int(r.fit_on_pass.sum()),
                proxy_selected=int(r.selected.sum()),
                proxy_selected_p5=int(r.selected_hit.sum()),
                control=int(r.new_control.sum()),
                control_selected=int(r.new_control_selected.sum()),
            )
            for col in ["det_diff", "hit_diff"]:
                omit = [r.loc[r.region.ne(v), col].mean() for v in r.region.unique()]
                row.update(
                    {col: r[col].mean(), col + "_omit_min": min(omit), col + "_omit_max": max(omit)}
                )
            tab.append(row)
    write(tab, "pilot_transfer", dest)
    bysky = x.groupby("region").agg(
        trials=("trial", "size"),
        stars=("star", "nunique"),
        synthetic=("synthetic_det", "sum"),
        proxy=("admitted", "sum"),
        synthetic_p5=("reference_hit", "sum"),
        proxy_p5=("hit5", "sum"),
        empirical_p5=("empirical_p5", "sum"),
        proxy_selected=("selected", "sum"),
    )
    write(bysky.reset_index(), "pilot_regions", dest)
    print("Matched geometry comparison", tab[0])


def accum(z, weights):
    return np.sum(weights * np.asarray(z)) / np.sum(weights) if np.sum(weights) > 0 else np.nan


def calibration(a):
    """Check the saved native covariance and back-solve the dark mass function."""
    idx = a.index[a.admitted]
    if not len(idx):
        return
    rows = a.loc[idx]
    payload = np.frombuffer(b"".join(rows.solution), dtype="<f8").reshape(-1, 90)
    require(np.isfinite(payload).all(), "Non-finite native fit or covariance")
    theta = payload[:, :12]
    parcol = "parallax_fitted_mas" if "parallax_fitted_mas" in rows else "parallax_corrected_mas"
    checks = [(5, "period_days"), (6, "eccentricity"), (2, parcol)]
    for i, col in checks:
        require(
            np.allclose(theta[:, i], rows[col], rtol=1e-7, atol=1.0e-8),
            "Parameter packing mismatch " + col,
        )
    ix = 12 + 5 * 6 // 2 + 5
    require(
        np.allclose(np.sqrt(payload[:, ix]), rows.sigma_period_days, rtol=1e-5, atol=1e-7),
        "Period covariance mismatch",
    )
    m = rows.get("native_mj", rows.fit_mj) / MJ
    require(
        np.allclose(
            m ** 3 / (rows.host_msun + m) ** 2, rows.mass_function_msun, rtol=1.0e-8, atol=1.0e-18
        ),
        "Mass-function check failed",
    )
    # Cross-check the Campbell photocentre computed from A B F G.
    A, B, F, G = theta[:, 8:12].T
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    a0 = np.sqrt(u + np.sqrt(np.maximum(0, u * u - v * v)))
    require(np.allclose(a0, rows.a0_mas, rtol=1.0e-6), "Thiele-Innes amplitude mismatch")
    if "archive_mj" in rows:
        comp = rows.archive_mj.to_numpy() * 0.00095459423
        raw = (a0 / theta[:, 2]) ** 3 / (theta[:, 5] / 365.25) ** 2
        require(
            np.allclose(raw, comp ** 3 / (rows.host_msun + comp) ** 2, rtol=1.0e-6, atol=1.0e-18),
            "Uncorrected mass convention mismatch",
        )
        require(
            np.allclose(theta[:, 2] - rows.parallax_bias_mas, rows.parallax_corrected_mas),
            "Bias mismatch",
        )
    fm = (a0 / rows.parallax_corrected_mas.to_numpy()) ** 3 / (theta[:, 5] / 365.25) ** 2
    require(
        np.allclose(fm, rows.mass_function_msun, rtol=1.0e-6), "Astrometric mass function mismatch"
    )


def transition_table(sim):
    """A complete partition for every true band, including the missed column."""
    x = sim[sim.injected].copy()
    x["in_mass"] = np.select([x.true_mj.lt(5), x.true_mj.lt(20)], ["2-5", "5-20"], default="20-50")
    if x.telescope.iat[0] == "twins":
        x["in_mass"] = "twins"
    x["outcome"] = np.select(
        [~x.admitted, x.flag4, ~x.zero, x.fit_mj.lt(5), x.fit_mj.ge(20)],
        ["missed", "bit4", "other_warning", "zero_under5", "zero_over20"],
        default=x.fit_band,
    )
    codes = ["missed", "bit4", "other_warning", "zero_under5", "zero_over20", *BANDS]
    require(x.outcome.isin(codes).all(), "Unclassified response")
    rows = []
    for (profile, noise, group, mass, b), s in x.groupby(
        ["telescope", "noise", "group", "in_mass", "true_band"]
    ):
        r = dict(
            design=profile,
            noise=noise,
            group=group,
            true_mass=mass,
            true_band=b,
            trials=len(s),
            stars=s.star.nunique(),
            cadences=s.donor_id.nunique(),
            area=s.area.sum(),
            admitted=int(s.admitted.sum()),
            mass_pass_no_warning_cut=int((s.admitted & s.fit_mass).sum()),
            selected=int(s.selected.sum()),
            p5=int(s.hit5.sum()),
            selected_p5=int((s.selected & s.hit5).sum()),
        )
        for name in codes:
            r[name] = int(s.outcome.eq(name).sum())
            r[name + "_prob"] = accum(s.outcome.eq(name), s.area)
        r["prob_selected"] = accum(s.selected, s.area)
        r["prob_selected_p5"] = accum(s.selected & s.hit5, s.area)
        require(
            sum(r[k] for k in codes) == len(s) and sum(r[k] for k in BANDS) == s.selected.sum(),
            "Bad partition",
        )
        rows.append(r)
    return rows


def overview(sim):
    """Trials and rates, separated by the noise law, with no pooling of paired rows."""
    out, uncertainty, flags = [], [], []
    for (design, noise), a in sim.groupby(["telescope", "noise"]):
        for kind, d in [("control", a[~a.injected]), ("injected", a[a.injected])]:
            v = d[d.admitted]
            for bits, q in v.groupby("bits"):
                flags.append(
                    dict(
                        design=design,
                        noise=noise,
                        kind=kind,
                        bits=bits,
                        admitted=len(q),
                        fit5_20=int(q.fit_mass.sum()),
                        stars=q.star.nunique(),
                    )
                )
        for group in ["all", *GROUPS]:
            d = a if group == "all" else a[a.group.eq(group)]
            if not len(d):
                continue
            for label, keep in [
                ("control", ~d.injected),
                ("all", d.injected),
                ("main", d.true_mass),
                ("below", d.true_mj.lt(5)),
                ("above", d.true_mj.ge(20)),
            ]:
                if design == "twins" and label not in ("control", "all"):
                    continue
                z = d[keep]
                if not len(z):
                    continue
                cat = z[z.admitted]
                w = z[z.selected]
                row = dict(
                    design=design,
                    noise=noise,
                    group=group,
                    input=label,
                    trials=len(z),
                    stars=z.star.nunique(),
                    admitted=len(cat),
                    missed=int((~z.admitted).sum()),
                    flag4=int(z.flag4.sum()),
                    fit5_20=int(cat.fit_mass.sum()),
                    unflagged=int(z.zero.sum()),
                    selected=len(w),
                    stars_selected=w.star.nunique(),
                    selected_rate=accum(z.selected, z.area),
                    ess_selected=w.area.sum() ** 2 / (w.area ** 2).sum() if len(w) else 0,
                )
                if label != "control":
                    row.update(
                        hit5=int(z.hit5.sum()),
                        hit5_selected=int(w.hit5.sum()),
                        hit5_selected_rate=accum(z.hit5 & z.selected, z.area),
                        median_days=w.period_days.median(),
                        median_fit_mj=w.fit_mj.median(),
                    )
                out.append(row)
            if design == "twins":
                continue
            for key, z in [
                ("fit_mass", d[d.injected & d.admitted & d.fit_mass]),
                ("selected", d[d.injected & d.selected]),
                ("warning4", d[d.injected & d.fit_mass & d.flag4]),
            ]:
                if not len(z):
                    continue
                r = dict(
                    design=design,
                    noise=noise,
                    group=group,
                    cut=key,
                    n=len(z),
                    stars=z.star.nunique(),
                    under5=int(z.true_mj.lt(5).sum()),
                    over20=int(z.true_mj.ge(20).sum()),
                    leakage=accum(~z.true_mass, z.area),
                    p5=accum(z.hit5, z.area),
                    p1=accum(z.hit1, z.area),
                    overlap=accum(z.fit_band.eq(z.true_band), z.area),
                    p_1sig=accum(
                        (z.period_days - z.true_days).abs() <= z.sigma_period_days, z.area
                    ),
                    e_1sig=accum((z.eccentricity - z.true_e).abs() <= z.sigma_eccentricity, z.area),
                    e_abs_median=(z.eccentricity - z.true_e).abs().median(),
                    mass_rel_median=(z.fit_mj / z.true_mj - 1).abs().median(),
                    period_rel_median=z.err.median(),
                )
                lp = z[z.lp_P_16.notna() & z.lp_P_84.notna()]
                r.update(
                    n_long_intervals=len(lp),
                    long_68=accum(lp.true_days.between(lp.lp_P_16, lp.lp_P_84), lp.area),
                )
                uncertainty.append(r)
    return out, uncertainty, flags


def summary(profiles, dest, folder=INPUT, partial=False):
    counts, unc, flags, trans = [], [], [], []
    for profile in profiles:
        a = checked(profile, folder, partial)
        calibration(a)
        c, u, f = overview(a)
        counts.extend(c)
        unc.extend(u)
        flags.extend(f)
        trans.extend(transition_table(a))
        print(
            profile,
            len(a),
            "evaluations,",
            a.admitted.sum(),
            "admitted,",
            (a.selected & a.injected).sum(),
            "selected signals,",
            (a.selected & ~a.injected).sum(),
            "selected controls",
        )
        del a
    for rows, name in [
        (counts, "trial_counts"),
        (unc, "fit_errors"),
        (flags, "warning_masks"),
        (trans, "transfer"),
    ]:
        write(rows, name, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--profiles",
        nargs="+",
        choices=["field", "target", "hip", "twins"],
        default=["field", "target", "hip", "twins"],
    )
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    census(args.out)
    replay(args.out)
    summary(args.profiles, args.out)
