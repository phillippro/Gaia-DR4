"""Real Gaia epoch checks on the exact HipDR4 and Snowline cross-match.

Only the prepare and refit commands need upstream files or gaiamock.
The profile sampler is the released OpenOrbit sampler. Linear coefficient
draws use an independent QR solution, with the post-fit parallax correction.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit import INPUT, OUTPUT, MJ, band, observed, frame, write
from frames import verify_sources, raw, DEFAULT_ARCHIVE, require

COLS = ("t", "psi", "pf", "y", "sig", "transit_id")


def prepare(root, dest):
    verify_sources(root)
    hd = root / "rv-accelerations/HipDR4"
    hosts = pd.read_csv(hd / "phot/hosts.csv", index_col="source_id")
    parent = pd.read_csv(hd / "parent.csv", index_col="source_id")
    cmd = pd.read_csv(root / "gjcc-multipeak/v06/external/host/dwarf_G.csv").sort_values("m_msun")
    d, _ = raw(DEFAULT_ARCHIVE)
    common = d.index.intersection(hosts.index).sort_values()
    h = hosts.loc[
        common,
        [
            "hip",
            "M1",
            "M1_origin",
            "clean_host",
            "phot_g_mean_mag",
            "bp_rp",
            "ipd_frac_multi_peak",
            "openorbit",
        ],
    ].rename(columns={"M1": "hip_mass"})
    h["nss_ast_orbit"] = parent.loc[common, "nss_ast_orbit"]
    h["estimated_g"] = np.interp(d.loc[common, "M1"], cmd.m_msun, cmd.M_G_monotone) + 5 * np.log10(
        d.loc[common, "d"] / 10.0
    )
    h["estimated_colour"] = np.interp(d.loc[common, "M1"], cmd.m_msun, cmd.bp_rp)
    require(
        len(h) == 112 and h.openorbit.eq(d.loc[common, "o_P"].notna()).all(),
        "Candidate overlap changed",
    )
    rows = []
    for p in sorted((hd / "al").glob("*.parquet")):
        q = pd.read_parquet(p, columns=["source_id", *COLS])
        rows.append(q[q.source_id.isin(common)])
    a = pd.concat(rows).sort_values(["source_id", "t", "transit_id"]).reset_index(drop=True)
    h["n"] = a.groupby("source_id").size()
    require(h.n.min() >= 13 and len(a) == h.n.sum(), "Missing measured transits")
    dest.mkdir(parents=True, exist_ok=True)
    h.to_csv(dest / "overlap.tsv", sep="\t")
    a.to_parquet(dest / "overlap.parquet", compression="zstd", index=False)
    print("Shared systems", len(h), "actual transits", len(a), flush=True)


def shared(folder):
    d, _ = raw(DEFAULT_ARCHIVE)
    h = pd.read_csv(
        folder / "overlap.tsv", index_col="source_id", sep="\t", float_precision="round_trip"
    )
    h = h.join(d)
    h["primary"] = h.index.isin(observed().source_id)
    h["in_hip_test"] = h.index.isin(frame().query("design=='hip'").source_id)
    require(len(h) == 112 and h.primary.sum() == 5 and h.in_hip_test.sum() == 58, "Bad overlap")
    return h


def invert(f, host):
    """Vectorized inverse dark mass function. Accept a scalar or an array of primaries."""
    a = np.cbrt(np.asarray(f) / host)
    x = a + a ** 3
    for _ in range(14):
        v = (x / (1.0 + x)) ** 2
        x -= (v * x - a ** 3) / (v * (1.0 + 2.0 / (1.0 + x)))
    return x * host * MJ


def posterior(sid, r, arrays, template):
    """Recreate the weighted profile sample, then draw linear parameters by QR."""
    from gaiamock.dr4 import long_period as lp
    from gaiamock.dr4.catalog import c_funcs

    th = r["parameters"]
    args = [np.ascontiguousarray(a[r["keep"]], dtype=float) for a in arrays]
    if r["template_used"]:
        args.append(np.ascontiguousarray(template[r["keep"]], dtype=float))
    generator = np.random.default_rng(int(sid))
    P, e, phase = th[5:8]
    z, w, ess, db = lp.draw(
        args, P, phase % (2.0 * np.pi), e, r["chi2_orbit"], generator, c_funcs()
    )
    if P > lp.P_MIN_SAMPLE and r.get("in_catalog", True):
        require(np.isclose(ess, r["lp_ess"], rtol=1.0e-5), "Native posterior weights disagree")
    r["profile_ess"] = float(ess)
    r["profile_dchi2"] = float(db)
    r["profile_n"] = len(w)
    require(np.isfinite(w).all() and np.all(w >= 0) and (w > 0).any(), "Bad importance weights")
    # Approximate a uniform log P prior over the same interval as a sensitivity check.
    # Importance factor (1/P)/(1/P^2) = P. Discard only zero-weight proposals.
    q = w > 0
    z, w = z[q], w[q] / w.sum()
    require(
        np.all(z[:, 0] > 0) and np.all((z[:, 1] >= 0) & (z[:, 1] < 1)), "Invalid retained support"
    )
    t, psi, pf, y, sigma = args[:5]

    def design(p, phi, ec):
        return lp._design(t, psi, pf, p, phi, ec, *args[5:]) / sigma[:, None]

    fitted = np.linalg.lstsq(design(P, phase, e), y / sigma, rcond=None)[0]
    np.testing.assert_allclose(fitted[4], th[2], rtol=2e-5, atol=1.0e-6)
    np.testing.assert_allclose(fitted[-4:], th[[9, 11, 8, 10]], rtol=5e-4, atol=5e-6)
    chi = np.sum((design(P, phase, e) @ fitted - y / sigma) ** 2)
    np.testing.assert_allclose(chi, r["chi2_orbit"], atol=2.0e-4, rtol=1.0e-5)
    # Stratified resampling. Repeated proposals get independent conditional draws.
    n = 4096
    rng = np.random.default_rng([1223062, int(sid)])
    i = np.searchsorted(np.cumsum(w), (np.arange(n) + rng.random(n)) / n)
    p = 1.0 / z[i, 0]
    ec = z[i, 1]
    freq, counts = np.unique(i, return_counts=True)
    blocks = []
    for j, size in zip(freq, counts):
        f, ex, phi = z[j]
        X = design(1.0 / f, phi, ex)
        u, v = np.linalg.qr(X, mode="reduced")
        loc = u.T @ (y / sigma)
        noise = rng.standard_normal((len(loc), size))
        coef = np.linalg.solve(v, loc[:, None] + noise)
        blocks.append(np.vstack([coef[4], coef[-4:]]))
    plx, B, G, A, F = np.concatenate(blocks, axis=1)
    plx -= r["parallax_bias_mas"]
    orbit = np.empty((n, 2, 2))
    orbit[:, 0, 0] = A
    orbit[:, 0, 1] = F
    orbit[:, 1, 0] = B
    orbit[:, 1, 1] = G
    amplitude = np.linalg.svd(orbit, compute_uv=False)[:, 0]
    fm = np.where(plx > 0, (amplitude / plx) ** 3 / (p / 365.25) ** 2, np.nan)
    require(np.isfinite(fm).all() and (fm > 0).all(), "Nonpositive parallax or mass function")
    return pd.DataFrame(
        dict(
            source_id=int(sid),
            draw=np.arange(n),
            days=p,
            e=ec,
            parallax_mas=plx,
            a0_mas=amplitude,
            mass_function_msun=fm,
        )
    )


def refit(folder, dest):
    import gaiamock
    import gaiamock.dr4 as dr

    require(gaiamock.__version__ == "1.1.0", "Use the original released solver")
    h = shared(folder)
    epochs = pd.read_parquet(folder / "overlap.parquet")
    out, draws = [], []
    for i, (sid, a) in enumerate(epochs.groupby("source_id")):
        s = h.loc[sid]
        t, psi, pf, y, sigma, trid = [a[k].to_numpy() for k in COLS]
        k = dr.k_for_fit(s.phot_g_mean_mag, s.bp_rp)[0]
        r = dr.fit_catalog_solution(
            t,
            psi,
            pf,
            y,
            sigma / k,
            s.phot_g_mean_mag,
            s.bp_rp,
            np.nan,
            source_id=int(sid),
            transit_id=trid,
            ipd_frac_multi_peak=s.ipd_frac_multi_peak,
            run_jackknife="auto",
        )
        row = dict(
            source_id=int(sid),
            admitted=bool(r["in_catalog"]),
            status=r["status"],
            template=r["template_used"],
            bits=int(r.get("flag_bits", -1)),
            n=len(t),
        )
        for col in [
            "period_days",
            "sigma_period_days",
            "mass_function_msun",
            "eccentricity",
            "lp_ess",
            "lp_P_025",
            "lp_P_16",
            "lp_P_50",
            "lp_P_84",
            "lp_P_975",
            "lp_fm_16",
            "lp_fm_50",
            "lp_fm_84",
            "lp_a0_over_error",
            "parallax_bias_mas",
        ]:
            row[col] = r.get(col, np.nan)
        out.append(row)
        if s.primary:
            require(
                row["admitted"] and row["bits"] == 0 and row["period_days"] > 1000.0,
                "Changed candidate status",
            )
            temp = dr.field_template(t, trid, s.bp_rp)
            draws.append(posterior(sid, r, [t, psi, pf, y, sigma * (r["k"] / k)], temp))
            print(
                "Candidate",
                sid,
                round(row["period_days"], 1),
                "d, ESS",
                round(row["lp_ess"]),
                flush=True,
            )
        if (i + 1) % 20 == 0:
            print("Systems", i + 1, flush=True)
    d = pd.DataFrame(out)
    require(len(d) == len(h) and len(draws) == 5, "Missing observed fit")
    dest.mkdir(parents=True, exist_ok=True)
    d.to_csv(dest / "overlap_fits.tsv", index=False, sep="\t")
    pd.concat(draws, ignore_index=True).to_parquet(
        dest / "orbit_draws.parquet", compression="zstd", index=False
    )
    print("Shared orbit admissions", d.admitted.sum(), flush=True)


def quant(v, w):
    i = np.argsort(v)
    z = np.cumsum(w[i]) - 0.5 * w[i]
    return np.interp([0.16, 0.5, 0.84], z / w.sum(), v[i])


def validate(folder, dest):
    a = shared(folder)
    d = pd.read_csv(
        folder / "overlap_fits.tsv", sep="\t", index_col="source_id", float_precision="round_trip"
    )
    d = d.rename(columns={"n": "n_fit"})
    a = a.join(d)
    require(
        a.index.is_unique and d.index.is_unique and a.n.eq(a.n_fit).all(), "Mismatched source list"
    )
    a["admission_agree"] = a.admitted.eq(a.openorbit)
    a["warning_agree"] = a.bits.eq(a.o_flag_bits)
    a["period_rel"] = np.abs(a.period_days / a.o_P - 1)
    a["delta_g"] = a.estimated_g - a.phot_g_mean_mag
    a["delta_colour"] = a.estimated_colour - a.bp_rp
    a["hip_ratio"] = a.hip_mass / a.M1
    b = a[a.admitted & a.openorbit]
    a["fit_mj"] = np.nan
    a.loc[b.index, "fit_mj"] = invert(b.mass_function_msun.to_numpy(), b.M1.to_numpy())
    a["mass_rel"] = np.abs(a.fit_mj / a.om - 1)
    rows = []
    for label, q in [("all", a), ("screened", a[a.clean]), ("primary", a[a.primary])]:
        kept = q[q.admitted & q.openorbit]
        rows.append(
            dict(
                scope=label,
                n=len(q),
                hip_test=int(q.in_hip_test.sum()),
                accepted=int(q.admitted.sum()),
                matched_admissions=int(q.admission_agree.sum()),
                joint_accept=len(kept),
                matched_masks=int(kept.warning_agree.sum()),
                max_period_rel=kept.period_rel.max(),
                max_mass_rel=kept.mass_rel.max(),
                max_mag_difference=q.delta_g.abs().max(),
                median_abs_color=q.delta_colour.abs().median(),
                median_abs_mass=(q.hip_ratio - 1).abs().median(),
                nss_ast=int(q.nss_ast_orbit.sum()),
            )
        )
    write(rows, "overlap_validation", dest)
    write(a.reset_index(), "overlap_details", dest)
    primary = a[a.primary]
    require(
        primary.admission_agree.all()
        and primary.warning_agree.all()
        and primary.period_rel.max() < 1.0e-4,
        "Primary native fit disagrees with reference",
    )
    draws = pd.read_parquet(folder / "orbit_draws.parquet")
    require(
        set(draws.source_id) == set(primary.index)
        and len(draws) == 5 * 4096
        and not draws.duplicated(["source_id", "draw"]).any(),
        "Incomplete profile draws",
    )
    fm = (draws.a0_mas / draws.parallax_mas) ** 3 / (draws.days / 365.25) ** 2
    require(
        np.allclose(fm, draws.mass_function_msun, atol=1.0e-17, rtol=1.0e-8),
        "Inconsistent projection",
    )
    result = []
    for sid, s in primary.iterrows():
        m = draws[draws.source_id.eq(sid)]
        p = m.days.to_numpy()
        e = m.e.to_numpy()
        require(abs(np.median(p) / s.lp_P_50 - 1) < 0.01, "Native median period mismatch")
        for kind, host in [("adopted", s.M1), ("HipDR4", s.hip_mass)]:
            mass = invert(m.mass_function_msun.to_numpy(), host)
            bands = band(p, host, mass)
            fitted = invert(s.mass_function_msun, host)
            fixed = band(s.period_days, host, fitted).item()
            for name, w in [("frequency", np.ones_like(p)), ("log_period", p)]:
                w = w / w.sum()
                fit = (mass >= 5) & (mass < 20)
                r = dict(
                    source_id=int(sid),
                    hip=int(s.hip),
                    host_assumption=kind,
                    prior=name,
                    host_msun=host,
                    oo_days=s.o_P,
                    nss_days=s.n_P,
                    oo_mass=s.om,
                    refit_mj=fitted,
                    native_ess=s.lp_ess,
                    retained=len(m),
                    fit_band=fixed,
                    p_same_band=np.dot(w, bands == fixed),
                    p_fit_mass=np.dot(w, fit),
                    p_centre_and_fit=np.dot(w, fit & (bands == "centre")),
                    p_long=np.dot(w, p > 1.3 * s.period_days),
                )
                for name, v in [("days", p), ("mass", mass), ("e", e)]:
                    for q, val in zip([16, 50, 84], quant(v, w)):
                        r[name + "_" + str(q)] = val
                for key in ("below", "inner", "centre", "outer", "above"):
                    r["p_" + key] = np.dot(w, bands == key)
                result.append(r)
    write(result, "orbit_stability", dest)
    print(pd.DataFrame(rows).to_string(index=False))
    print(
        pd.DataFrame(result)
        .query("host_assumption=='adopted' and prior=='frequency'")[
            [
                "hip",
                "oo_days",
                "nss_days",
                "days_16",
                "days_50",
                "days_84",
                "e_50",
                "fit_band",
                "p_centre",
                "p_fit_mass",
            ]
        ]
        .to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, help="Optional Gaia-DR4 snapshot directory for rebuilding transits"
    )
    parser.add_argument(
        "--refit", action="store_true", help="Refit actual epochs and rerun native sampling"
    )
    parser.add_argument("--inputs", type=Path, default=INPUT)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.source:
        prepare(args.source, args.inputs)
    if args.refit:
        refit(args.inputs, args.inputs)
    validate(args.inputs, args.out)
