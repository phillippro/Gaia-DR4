"""Cross-identifications and pair checks. Source identifiers always stay strings."""

import numpy as np
import pandas as pd

from download import ROOT, batches

# DR3-less systems with separate plausible Gaia detections after the cone check.
# Components of an unresolved BC pair are never counted as two Gaia detections.
BY_CONE = {
    "J0429-3123B": "4872659471264137344",
    "J0609-3549": "2885863400350524160",
    "J1424+0917": "1176717792386251648",  # other detection lacks proper motion
    "J1735+2634B": "4594186745415135616",  # component assignment uncertain
    "J1845-6357B": "6439125097428575360",  # also independently found in NSS
    "J0024-2708B": "2322561156530353280",  # LHS 1070 BC, assignment uncertain
}
PREVIOUS = {"5353626573566855040": "Luhman 16", "6412596012147286784": "epsilon Indi"}
JUP = 1047.35


def table(root, name):
    ids = {
        k: str
        for k in (
            "source_id",
            "source_id_secondary",
            "dr3_source_id",
            "dr3_id",
            "companion_id",
            "transit_id",
            "target_id",
            "reference_id",
            "id1",
            "id2",
        )
    }
    return pd.read_csv(root / f"{name}.csv", dtype=ids)


def sep(ra, dec, ra2, dec2):
    """Great circle separation in arcseconds."""
    s = (
        np.sin(np.deg2rad(dec - dec2) / 2) ** 2
        + np.cos(np.deg2rad(dec)) * np.cos(np.deg2rad(dec2)) * np.sin(np.deg2rad(ra - ra2) / 2) ** 2
    )
    return 7200 * np.rad2deg(np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def match(root):
    c = table(root, "ucdc").rename(columns={"source_id": "dr3_source_id"})
    m = pd.concat([table(root, f"ucdc_match{i}") for i in range(4)])
    m = m[m.probable_match].copy()
    if (
        m.dr3_source_id.duplicated().any()
        or m.source_id.duplicated().any()
        or c.short_name.duplicated().any()
    ):
        raise ValueError("Check ambiguous crossmatch")
    c = c.merge(
        m[["dr3_source_id", "source_id", "angular_distance", "magnitude_difference"]],
        on="dr3_source_id",
        how="left",
        validate="many_to_one",
    )
    c["match"] = np.where(c.source_id.notna(), "neighbourhood", "none")
    fallback = pd.concat([table(root, name) for name in ("ucdc_fallback", "verify_cones")])
    fallback = fallback.drop_duplicates("source_id")
    cones = pd.concat([table(root, f"ucdc_cone{i}") for i in range(2)])
    for i, r in c[c.source_id.isna()].iterrows():
        if r.short_name in BY_CONE:
            sid = BY_CONE[r.short_name]
            cand = cones[cones.source_id == sid]
            if len(cand) != 1:
                raise ValueError(f"Revisit cone for {r.short_name}")
            c.loc[i, ["source_id", "match"]] = [sid, "cone review"]
        elif pd.notna(r.dr3_source_id):
            # Some DR4 sources lack a full astrometric solution. Use exact ID
            # with G and position checks, or a unique propagated cone match.
            off = sep(
                r.ra + 1.5 * r.pmra / 3.6e6 / np.cos(np.deg2rad(r.dec)),
                r.dec + 1.5 * r.pmdec / 3.6e6,
                fallback.ra,
                fallback.dec,
            )
            same = fallback.source_id == r.dr3_source_id
            consistent = (fallback.phot_g_mean_mag - r.mag_g).abs() < 0.5
            # UCDC has a 1-degree declination discrepancy for G 239-25 A.
            if r.short_name == "J1442+6603A":
                accept = same & consistent & ((fallback.dec - r.dec - 1).abs() < 0.001)
            else:
                accept = (off < 0.5) & consistent
            if accept.sum() == 1:
                c.loc[i, ["source_id", "match"]] = [
                    fallback.loc[accept, "source_id"].iloc[0],
                    "DR3 follow-up",
                ]
    if c.source_id.dropna().duplicated().any():
        raise ValueError("One Gaia solution assigned to multiple objects")
    sources = pd.concat([m, fallback, cones, table(root, "orbit_sources")]).drop_duplicates(
        "source_id"
    )
    return c, sources


def nss(root):
    a = table(root, "nss_quality")
    for j in ("1", "2"):
        a["mg" + j] = a["phot_g_mean_mag" + j] + 5 * np.log10(a.plx) - 10
    a["sep_arcsec"] = sep(a.ra1, a.dec1, a.ra2, a.dec2)
    a["au"] = a.sep_arcsec * 1000 / a.plx
    a["pm_min"] = np.minimum(np.hypot(a.pmra1, a.pmdec1), np.hypot(a.pmra2, a.pmdec2))
    a["dv"] = 4.74047 * np.hypot(a.pmra1 - a.pmra2, a.pmdec1 - a.pmdec2) / a.plx
    # Ratio to the escape speed at projected separation for a fiducial 1 Msun.
    a["speed_ratio"] = a.dv * np.sqrt(a.au) / 42.122
    a["consistent"] = (
        ((a.parallax1 - a.plx).abs() < 0.15 * a.plx)
        & ((a.parallax2 - a.plx).abs() < 0.15 * a.plx)
        & (a.parallax1 / a.parallax_error1 > 5)
        & (a.parallax2 / a.parallax_error2 > 5)
        & (a.pm_min > 30)
        & (a.speed_ratio < 1.5)
    )
    a["follow"] = (
        a.consistent
        & (a.pm_min > 80)
        & (a.speed_ratio < 0.8)
        & (a.mg2 > 17)
        & ~a.id1.isin(PREVIOUS)
    )
    cut = a[a.follow]
    parts = []
    for j in ("1", "2"):
        cols = [c for c in cut if c.endswith(j)]
        frame = cut[cols].rename(columns={c: c[:-1] for c in cols})
        parts.append(frame.rename(columns={"id": "source_id"}))
    return a, pd.concat(parts)


def screen(root):
    c, sources = match(root)
    p, extra = nss(root)
    sources = pd.concat([sources, extra]).drop_duplicates("source_id").set_index("source_id")
    spec = c.sptopt.fillna("") + " " + c.sptnir.fillna("")
    c["consider"] = (
        spec.str.contains("[LT][0-9]")
        | ((c.mass < 0.08) & spec.str.contains("M[789]"))
        | (c.sys_num == 175)
    )
    c["consider"] &= ~c.sys_num.isin([273, 151, 205]) & (c.discovery_name != "GJ 1001 A")
    c["consider"] |= c.short_name.isin(BY_CONE) | (c.sys_num == 207)
    c["distinct"] = c.groupby("sys_num").source_id.transform("nunique") >= 2
    records = {}
    for row in c[c.consider & c.source_id.notna()].itertuples():
        others = c[
            (c.sys_num == row.sys_num) & c.source_id.notna() & (c.source_id != row.source_id)
        ]
        if others.empty:
            continue
        g = sources.loc[row.source_id]
        comp = sources.loc[others.source_id]
        other = sep(comp.ra, comp.dec, g.ra, g.dec).idxmin()
        # In multiples use the published wide host where an inner pair is unresolved.
        if row.sys_num in (257, 261, 277, 278):
            other = comp.phot_g_mean_mag.idxmin()
        records[row.source_id] = (other, "UCDC")
    for q in p[p.follow].itertuples():
        records.setdefault(q.id2, (q.id1, "NSS"))
        if q.mg1 > 16:
            records.setdefault(q.id1, (q.id2, "NSS"))
    orbits = table(root, "orbits")
    for o in orbits.itertuples():
        if o.source_id not in PREVIOUS and pd.isna(o.flag) and o.mass_secondary < 0.075:
            records[o.source_id_secondary] = (o.source_id, "dynamical")
    return c, p, sources, records


def orbit_table(root):
    t = pd.concat([table(root, name) for name in ("inner_orbits", "inner_multiple")])
    # Prefer Orbital to OrbitalAlternative in a duplicate pair.
    return (
        t.sort_values(["source_id", "solution_type"])
        .drop_duplicates("source_id")
        .set_index("source_id")
    )


def targets(root, out=None):
    c, p, tab, records = screen(root)
    lit = table(ROOT, "targets").set_index("source_id")
    if not lit.index.is_unique or not set(lit.index).issubset(records):
        raise ValueError("Check literature assignments")
    candidates = c[c.source_id.notna()].set_index("source_id")
    orbs = orbit_table(root)
    resolved = table(root, "resolved_ms")
    selected = []
    for sid, (other, method) in records.items():
        if sid == other:
            raise ValueError("Both components matched the same DR4 ID")
        A, B = tab.loc[other], tab.loc[sid]
        dist = sep(A.ra, A.dec, B.ra, B.dec)
        ids = (sid, other)
        pair = p[p.id1.isin(ids) & p.id2.isin(ids)]
        angle = None
        if len(pair):
            if len(pair) != 1:
                raise ValueError("Duplicate resolved solution")
            angle = pair.plx.iloc[0]
        full = resolved[resolved.source_id.isin(ids) & resolved.source_id_secondary.isin(ids)]
        ref = "DR4"
        a = A
        if not np.isfinite(a.parallax) and other in candidates.index:
            a = candidates.loc[other].copy()
            for col, err in [
                ("parallax", "parallax_err"),
                ("pmra", "err_pmra"),
                ("pmdec", "err_pmdec"),
            ]:
                a[col + "_error"] = a[err]
            ref = "UCDC"
        parallax = angle if angle is not None else B.parallax
        if not np.isfinite(parallax) or parallax <= 0:
            parallax = a.parallax
        proj = 1000 * dist / parallax
        dpm = np.hypot(B.pmra - a.pmra, B.pmdec - a.pmdec)
        dp = B.parallax - a.parallax
        ep = np.hypot(B.parallax_error, a.parallax_error)
        em = np.sqrt(sum(x * x for x in (B.pmra_error, B.pmdec_error, a.pmra_error, a.pmdec_error)))
        # Generous consistency screen. Does not establish binding. Use a 2-solar-
        # mass scale for the speed check, plus uncertainty in the proper motions.
        dv = 4.74047 * dpm / parallax
        esc = 42.122 * np.sqrt(2 / proj)
        if not np.isfinite([dp, ep, dpm, em, proj]).all() or parallax <= 0:
            quality = "unverified"
        elif abs(dp) > 0.05 * parallax + 3 * ep:
            quality = "parallax"
        elif dv > esc + 3 * 4.74047 * em / parallax:
            quality = "motion"
        elif proj > 10000:
            quality = "very wide"
        else:
            quality = "consistent"

        r = candidates.loc[sid] if sid in candidates.index else {}
        age_mass = r.get("mass", np.nan)
        model = 0.012 < age_mass < 0.075 and age_mass < r.get("err_massupper", 1) < 0.075
        tier = "model" if model else ("NSS photometry" if method == "NSS" else "ultracool")
        mass, assumption = (age_mass * JUP, "UCDC model") if model else (50.0, "fiducial")
        name = r.get("short_name", "DR4 " + sid)
        if sid in lit.index:
            note = lit.loc[sid]
            name, tier = note.label, note.tier
            if np.isfinite(note.mass_mj):
                mass, assumption = note.mass_mj, "targets.csv"
            elif tier in ("composite", "ambiguous"):
                mass, assumption = np.nan, "unassigned"
        if not (proj > 0 and parallax > 0):
            raise ValueError(f"Invalid distance for {sid}")
        comp = candidates.loc[other].discovery_name if other in candidates.index else ""
        o = orbs.loc[sid] if sid in orbs.index else {}
        selected.append(
            dict(
                name=name,
                source_id=sid,
                companion_id=other,
                companion=comp,
                ucdc_system=r.get("sys_num", np.nan),
                dr3_id=r.get("dr3_source_id", ""),
                literature_name=r.get("discovery_name", ""),
                spt_opt=r.get("sptopt", ""),
                spt_ir=r.get("sptnir", ""),
                tier=tier,
                selection=method,
                match=r.get("match", method),
                pair_check=quality,
                companion_astrometry=ref,
                separation_arcsec=dist,
                projected_au=proj,
                parallax_mas=parallax,
                parallax_target=B.parallax,
                parallax_other=a.parallax,
                diff_plx_mas=dp,
                sigma_diff_plx=ep,
                diff_pm_masyr=dpm,
                sigma_pm_combined=em,
                dv_kms=dv,
                ref_escape_kms=esc,
                nss_pair=full.solution_type.iloc[0] if len(full) else "",
                ra=B.ra,
                dec=B.dec,
                g=B.phot_g_mean_mag,
                ruwe=B.ruwe,
                unreliable=B.unreliable_astrometry,
                ipd_multi_pct=B.ipd_frac_multi_peak,
                mass_for_sim_mj=mass,
                mass_basis=assumption,
                ucdc_mass_solar=age_mass,
                nss_period=o.get("period", np.nan),
                nss_alpha=o.get("semi_major_axis", np.nan),
                nss_type=o.get("solution_type", ""),
            )
        )
    result = pd.DataFrame(selected).sort_values("source_id").reset_index(drop=True)
    frozen = {sid for group in batches().values() for sid in group}
    if not set(result.source_id).issubset(frozen):
        raise ValueError("Source selection changed. Check the frozen input list.")
    if out is not None:
        out.mkdir(exist_ok=True, parents=True)
        result.to_csv(out / "targets.csv", index=False, float_format="%.10g")
        orbit = table(root, "orbits")
        orbit["disposition"] = [
            PREVIOUS.get(s, "MROnly" if pd.notna(f) else "follow")
            for s, f in zip(orbit.source_id, orbit.flag)
        ]
        orbit[
            [
                "source_id",
                "source_id_secondary",
                "mass_primary",
                "mass_secondary",
                "mass_secondary_lower",
                "mass_secondary_upper",
                "disposition",
            ]
        ].to_csv(out / "dynamical_screen.csv", index=False)
        summary = p.loc[
            p.consistent,
            [
                "id1",
                "id2",
                "solution_type",
                "plx",
                "sep_arcsec",
                "mg1",
                "mg2",
                "pm_min",
                "speed_ratio",
                "follow",
            ],
        ]
        summary.to_csv(out / "nss_screen.csv", index=False, float_format="%.8g")
        c["retained"] = c.source_id.isin(result.source_id)
        c.sort_values(["sys_num", "short_name"])[
            [
                "sys_num",
                "short_name",
                "dr3_source_id",
                "source_id",
                "match",
                "angular_distance",
                "magnitude_difference",
                "consider",
                "distinct",
                "retained",
            ]
        ].to_csv(out / "crossmatch.csv", index=False)
        mass = table(root, "inner_masses")
        mass = mass[["source_id", "m1", "m2_lower", "m2_upper"]]
        orbs.join(mass.set_index("source_id"), how="left")[
            [
                "solution_type",
                "period",
                "period_error",
                "eccentricity",
                "t_periastron",
                "semi_major_axis",
                "semi_major_axis_error",
                "m1",
                "m2_lower",
                "m2_upper",
            ]
        ].to_csv(out / "catalog_orbits.csv", float_format="%.9g")
    return result


if __name__ == "__main__":
    selected = targets(ROOT / "observed", ROOT / "results")
    print(pd.crosstab(selected.tier, selected.pair_check))
