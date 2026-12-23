"""Photometric and spectroscopic checks for Hipparcos–Gaia acceleration targets.

Use Gaia DR4 catalogue astrophysics and a sequence of main-sequence stars,
not a dynamical primary-mass prior. The error envelope is a sensitivity
range, not a Bayesian credible interval. All source IDs are int64.
"""

from pathlib import Path
import pandas as pd, numpy as np, requests


def prior_file(f):
    for root in [Path("inputs"), Path("../prevcode"), Path("..")]:
        if (root / f).exists():
            return root / f
    raise FileNotFoundError(f)


def eem():
    grid = Path(__file__).with_name("eem_grid.csv")
    if grid.exists():
        return np.loadtxt(grid, delimiter=",", skiprows=1).T
    p = Path(__file__).with_name("EEM.txt")
    if not p.exists():
        u = "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt"
        r = requests.get(u, timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    lines = p.read_text().splitlines()
    assert any("Version 2022.04.16" in v for v in lines[:12])
    t = []
    for line in lines[23:]:
        if line.startswith("#"):
            break
        s = line.split()
        try:
            t.append([float(s[i]) for i in [30, 11, 13, 12, 8, 7, 1]])
        except (ValueError, IndexError):
            pass
    t = np.array(t)
    t = t[(t[:, 0] >= 0.102) & (t[:, 0] <= 1.61)]
    assert all(np.diff(t[:, 0]) < 0) and all(np.diff(t[:, 1]) > 0)
    return t[::-1].T


def mags(m, seq):
    mass, C, G, GR, BV, V, Teff = seq
    g, gr, c, v, bv = [np.interp(m, mass, i) for i in [G, GR, C, V, BV]]
    return np.array([g, g - gr + c, g - gr, v + bv, v])


def model(q, seq):
    m = np.linspace(0.14, 1.61, 1060)
    f1 = 10 ** (-0.4 * mags(m, seq))
    f2 = 10 ** (-0.4 * mags(m * q, seq)) if q > 0 else f1 * 0.0
    F = f1 + f2
    G, BP, RP, B, V = -2.5 * np.log10(F)
    C = BP - RP
    beta = f2 / F
    gfac = abs(q / (1 + q) - beta[0])
    redfac = abs(q / (1 + q) - beta[2])
    # In circular or eccentric orbits, a_ph/(P/yr)^(2/3) only depends on both masses and the flux ratio.
    r = ((1 + q) * m) ** (1 / 3)
    return np.array([C, G, B - V, m, r * gfac, r * redfac, r * q / (1 + q)])[..., ::-1]


def gather():
    p = pd.read_csv(prior_file("parent.csv")).set_index("source_id")
    s = pd.read_csv("stars.csv", index_col="source_id")
    h = pd.read_csv(prior_file("hip2.csv"), index_col="hip")[["b_v", "e_b_v", "hp_mag"]]
    a = pd.read_csv(
        "stellar.csv", index_col="source_id", dtype={"flags_flame": str, "flags_flame_spec": str}
    )
    assert len(s) == len(a) == len(p) == 10307 and s.index.equals(p.index) and a.index.is_unique
    x = p.join(s.drop(columns=p.columns.intersection(s.columns))).join(a).join(h, on="hip")
    assert x.hp_mag.notna().all()
    return x


def read_small(name):
    return pd.read_csv(f"small/{name}.csv")


def mark(x):
    p = x.index
    n = pd.concat(
        [pd.read_parquet(prior_file(s)) for s in ["nspec2.parquet", "orbits_supp.parquet"]]
    )
    n = n[n.source_id.isin(p)]
    assert x.nss_ast_orbit.eq(
        p.isin(n[n.solution_type.str.startswith(("Orbital", "VIMO"))].source_id)
    ).all()
    assert x.nss_spec_orbit.eq(p.isin(n[n.solution_type.str.contains("SB")].source_id)).all()
    assert x.nss_eclipse.eq(p.isin(n[n.solution_type.str.contains("Eclipsing")].source_id)).all()
    x["NSS_SB2"] = p.isin(n[n.solution_type.str.contains("SB2")].source_id)
    x["nss_two_multi_any"] = p.isin(n.source_id)
    x["nss_orbit"] = x.nss_ast_orbit | x.nss_spec_orbit | x.nss_eclipse
    x["openorbit"] = x.oo_period_d.notna() | x.oo_flags.notna()
    x["no_orbit"] = ~x.openorbit & ~x.nss_orbit
    has_p = n.period.gt(0) & ~n.solution_type.str.startswith("Pulsation")
    # For PulsationSB1 the orbital period is P2. PulsationTrendSB1 lacks a second Keplerian.
    x["nss_kepler"] = p.isin(n[has_p | n.solution_type.eq("PulsationSB1")].source_id)
    x["no_kepler"] = ~x.openorbit & ~x.nss_kepler
    x["spec_trend"] = p.isin(read_small("nss_non_linear_spectro").source_id)
    x["vim"] = p.isin(read_small("nss_vim_fl").source_id)
    x["asoi"] = p.isin(read_small("gaia_exoplanet_candidates").source_id)
    x["bh_alt"] = p.isin(read_small("bh_two_body_orbit").source_id)
    mult = pd.read_csv("multi.csv")
    x["multi_neighbor"] = p.isin(mult.source_id)
    r = pd.read_csv("resolved.csv")
    rs = read_small("nss_resolved_pair_supp")
    if len(rs):
        r = pd.concat([r, rs])
    x["resolved"] = p.isin(r.source_id) | p.isin(r.source_id_secondary)
    r = read_small("resolved_pair_orbit")
    x["pair_orbit"] = p.isin(r.source_id) | p.isin(r.source_id_secondary)
    for name in [
        "rv_combined_orbital_solutions",
        "rv_constrained_multiple_systems",
        "rv_constrained_single_systems",
    ]:
        x[name] = p.isin(read_small(name).source_id)
    x["gaia_rv_prior"] = (
        x.rv_combined_orbital_solutions
        | x.rv_constrained_multiple_systems
        | x.rv_constrained_single_systems
    )
    x["known_hip"] = p.isin(pd.read_csv("known.csv").source_id)
    x["known_pos"] = p.isin(pd.read_csv("known_positional.csv").source_id)
    x["known_planet"] = x.known_hip | x.known_pos
    x["no_prior_strict"] = (
        x.no_orbit
        & ~x.asoi
        & ~x.gaia_rv_prior
        & ~x.bh_alt
        & ~x.resolved
        & ~x.pair_orbit
        & ~x.vim
        & ~x.nss_two_multi_any
    )
    x["no_prior_known"] = x.no_prior_strict & ~x.known_planet
    return x


def color_interp(seq, ds):
    return np.array([np.interp(ds, seq[0], v, left=np.nan, right=np.nan) for v in seq[1:]])


def masses(x, seq):
    # Use the NSS parallax for consistency with the parent sample. Extinction sensitivity is checked explicitly.
    x["plx_cmd"] = x.parallax
    x["plx_snr"] = x.plx_cmd / x.parallax_error
    x["ext_valid"] = (
        x.ag.between(0, 3)
        & x.ebpminrp.between(0, 1.5)
        & ((x.ag / x.ebpminrp).between(1.4, 3) | (x.ag.lt(0.015) & x.ebpminrp.lt(0.01)))
    )
    a = x.ag.where(x.ext_valid, 0)
    e = x.ebpminrp.where(x.ext_valid, 0)
    x["C0"] = x.bp_rp - e
    x["MG_obs"] = x.phot_g_mean_mag + 5 * np.log10(x.plx_cmd / 100)
    x["MG"] = x.MG_obs - a
    x["bv0"] = x.b_v - e / 1.33
    x["sigma_bv"] = np.hypot(x.e_b_v.fillna(0.08), 0.07)
    x["sigma_cmd"] = np.hypot(0.21, np.hypot(5 / np.log(10) / x.plx_snr, 0.25 * a))
    ss = model(0.0, seq)
    G, bv, m, *_ = color_interp(ss, x.C0)
    x["dG"] = x.MG - G
    x["dG_raw"] = x.MG_obs - color_interp(ss, x.bp_rp)[0]
    x["bv_resid"] = x.bv0 - bv
    x["M_cmd"] = np.interp(x.MG, ss[1], ss[3], left=np.nan, right=np.nan)
    x["M_color"] = m
    x["M_cmd_raw"] = np.interp(x.MG_obs, ss[1], ss[3], left=np.nan, right=np.nan)
    x["color_ok"] = x.C0.between(0.38, 3.65)
    x["high_g"] = x.logg.fillna(x.logg_gspspec_calib).ge(3.9)
    x["dwarf"] = x.color_ok & x.dG.between(-1.30, 0.85) & (x.high_g | x.logg.isna())
    ms = x.color_ok & x.dG.between(-0.45, 0.60)
    x["spec_gravity_warn"] = x.logg_gspspec_calib.lt(3.8) | x.logg.lt(3.8)

    def choice(f):
        v = x[f]
        return v.where(v.between(0.1, 15))

    xp = choice("mass_flame")
    sp = choice("mass_flame_spec")
    gp = choice("mass_gspphot")
    xpok = xp.notna() & x.flags_flame.str[:2].eq("00") & x.flags_flame.str[2].isin(["0", "1"])
    spok = (
        sp.notna()
        & x.flags_flame_spec.str[:2].eq("00")
        & x.flags_flame_spec.str[2].isin(["0", "1"])
    )
    cmdok = x.dwarf & x.M_cmd.notna()
    # Priority XP FLAME, RVS FLAME, CMD when primary is consistent with a dwarf. Caution: no stellar mass if none is available.
    x["M1_origin"] = np.select(
        [xpok, spok, cmdok, xp.notna(), sp.notna(), gp.notna()],
        ["XP", "RVS", "CMD", "XP_warn", "RVS_warn", "GSP"],
        default="missing",
    )
    x["M1"] = (
        xp.where(xpok)
        .fillna(sp.where(spok))
        .fillna(x.M_cmd.where(cmdok))
        .fillna(xp)
        .fillna(sp)
        .fillna(gp)
    )
    modelmass = pd.concat([xp, sp, gp, x.M_cmd.where(x.dwarf), x.M_cmd_raw.where(x.dwarf)], axis=1)
    x["M_span"] = modelmass.max(axis=1) / modelmass.min(axis=1) - 1
    lower = pd.concat(
        [
            modelmass,
            x.mass_flame_lower.where(xp.notna()),
            x.mass_flame_spec_lower.where(sp.notna()),
        ],
        axis=1,
    )
    upper = pd.concat(
        [
            modelmass,
            x.mass_flame_upper.where(xp.notna()),
            x.mass_flame_spec_upper.where(sp.notna()),
        ],
        axis=1,
    )
    mag = np.where(x.dwarf, 0.1, 0.25)
    x["M1_lo"] = np.minimum(x.M1 * (1 - mag), lower.min(axis=1)).clip(lower=0.075)
    x["M1_hi"] = np.maximum(x.M1 * (1 + mag), upper.max(axis=1))
    x["mass_warn"] = x.M_span.gt(0.25) | x.M1.isna() | (~x.dwarf & ~(xpok | spok))

    # Differential single vs luminous near-equal main-sequence twin tracks.
    def score(G, bv):
        return ((x.MG - G) / x.sigma_cmd) ** 2 + ((x.bv0 - bv) / x.sigma_bv).fillna(0.0) ** 2

    x["chi_MS"] = score(G, bv)
    qgrid = np.linspace(0.8, 1, 41)
    y = np.array([color_interp(model(q, seq), x.C0) for q in qgrid])
    c = np.array([score(v[0], v[1]) for v in y])
    k = np.argmin(np.where(np.isfinite(c), c, np.inf), axis=0)
    x["chi_twin"] = c[k, np.arange(len(x))]
    x["q_best_color"] = np.where(x.chi_twin.notna(), qgrid[k], np.nan)
    x["delta_chi_twin"] = x.chi_MS - x.chi_twin
    x["twin_warn"] = x.color_ok & (
        (x.delta_chi_twin.gt(0) & x.chi_twin.lt(9))
        | x.dG.lt(-0.45) & x.dG.gt(-1.35)
        | x.dG_raw.between(-1.35, -0.45)
    )
    x["spec_warn"] = (
        x.NSS_SB2
        | x.rv_assumed_sb2.eq(True)
        | x.fraction_double_lined.gt(0.1)
        | x.n_sb2.gt(0)
        | x.ap_sb2.eq(True)
    )
    x["blend_warn"] = (
        x.ipd_frac_multi_peak.gt(2)
        | x.blended.gt(0)
        | x.multi_neighbor
        | x.resolved
        | x.pair_orbit
        | x.unreliable_g_photometry.eq(True)
    )
    x["clean_host"] = (
        x.dwarf
        & ms
        & x.high_g
        & ~x.spec_gravity_warn
        & ~x.twin_warn
        & ~x.spec_warn
        & ~x.blend_warn
        & ~x.mass_warn
        & x.plx_snr.gt(20)
        & (x.ext_valid | x.plx_cmd.gt(10))
    )
    return x


def main():
    x = masses(mark(gather()), eem())
    keep = "hip M1 M1_lo M1_hi M1_origin M_span mass_warn dwarf high_g spec_gravity_warn twin_warn spec_warn blend_warn clean_host no_orbit nss_kepler no_kepler no_prior_strict no_prior_known nss_orbit nss_two_multi_any openorbit spec_trend asoi bh_alt vim resolved pair_orbit multi_neighbor gaia_rv_prior rv_combined_orbital_solutions rv_constrained_single_systems rv_constrained_multiple_systems known_planet known_hip known_pos plx_cmd plx_snr phot_g_mean_mag bp_rp C0 MG MG_obs dG dG_raw ag ebpminrp ext_valid bv0 bv_resid sigma_bv sigma_cmd chi_MS chi_twin delta_chi_twin q_best_color M_cmd M_color M_cmd_raw mass_flame mass_flame_spec mass_gspphot flags_flame flags_flame_spec evolstage_flame evolstage_flame_spec ap_origin teff logg mh teff_gspspec_calib logg_gspspec_calib mh_gspspec_calib ipd_frac_multi_peak rv_assumed_sb2 fraction_double_lined NSS_SB2 n_sb2 vbroad phot_variable_best_class".split()
    assert x.M1.between(x.M1_lo, x.M1_hi).eq(x.M1.notna()).all()
    x[keep].to_csv("hosts.csv")
    print(x.M1_origin.value_counts())
    for v in keep:
        if x[v].dtype == "bool":
            print(v, int(x[v].sum()), int((x[v] & x.no_orbit).sum()))
    print(x[keep][x.hip.isin([59156, 63833])].T.to_string())
    print(x[x.clean_host & x.no_prior_known].shape)


if __name__ == "__main__":
    main()
