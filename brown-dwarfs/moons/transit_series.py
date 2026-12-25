"""Export accepted Gaia transits and a reproducible decomposition of the fit.

One row per visit, in time order within each target. For a source without
an assigned mass, the only displayed trial is the core free 1-300 day fit.
"""
import numpy as np
import pandas as pd

from catalog import orbit_table, table
from combined import merged
from epochs import blocks
from expanded_sensitivity import bank
from long_sensitivity import with_known_orbit
from orbit_limit import basis, best_fit
from search import angular, reflex, score, wave
from survey import model
from unified import additional_jobs


def decompose(s, period, coef):
    """AL orbit and the part that survives a weighted baseline refit."""
    orbit = wave(s.data, period) @ coef
    projected = s.resid(orbit / s.sigma)
    residual = s.z - projected
    return dict(
        null_residual_mas=s.z * s.sigma,
        orbital_al_mas=orbit,
        projected_orbit_mas=projected * s.sigma,
        residual_mas=residual * s.sigma,
        gain=s.z ** 2 - residual ** 2,
    )


def profile(t, sample, reference, bounded):
    sid = t["source_id"]
    s = model(sample, build=not bounded)
    if bounded:
        # Refit a single merged grid rather than choosing the published maximum.
        s.build(bank(s))
        host = t["mass_for_sim_mj"]
        limits = reflex(s.period, min(13.0, 0.3 * host), host, t["parallax_mas"])
        j, gain, coef, _ = best_fit(s, limits, basis(s))
        expected = [reference.grid_day, reference.score, reference.axis_mas]
    else:
        j = int(s.stat.argmax())
        gain, coef = s.gain[j], s.coeff[j]
        expected = [reference.open_day, reference.open_score, reference.open_alpha_mas]
    period = s.period[j]
    axis = angular(coef)[0]
    statistic = score(gain / s.chi, s.df0)
    np.testing.assert_allclose([period, statistic, axis], expected, rtol=1e-7, atol=1e-8)
    frames = decompose(s, period, coef)
    np.testing.assert_allclose(frames["gain"].sum(), gain, rtol=1e-8, atol=1e-8)
    d, order, known = sample
    period0, e0, tp0 = known if known is not None else (None, None, None)
    header = dict(
        source_id=sid,
        name=t["name"],
        companion_id=t["companion_id"],
        search="expanded" if bounded else "open",
        window=reference.window if bounded else "short",
        visits=len(d),
        ccd=int(d.n.sum()),
        order=order,
        known_period_d=period0,
        known_e=e0,
        known_tp_d=tp0,
        ra0_deg=d.ra0.iloc[0],
        dec0_deg=d.dec0.iloc[0],
        grid_day=period,
        axis_mas=axis,
        at_cap=reference.at_cap if bounded else None,
        cos_east_mas=coef[0],
        sin_east_mas=coef[1],
        cos_north_mas=coef[2],
        sin_north_mas=coef[3],
        dof=s.df0,
        chi2=s.chi,
        gain=gain,
        score=statistic,
    )
    series = pd.DataFrame(
        dict(
            source_id=sid,
            transit_id=d.transit_id,
            tcb_days_j2010=d.day,
            group7=blocks(d.day.to_numpy()) + 1,
            multipeak=d.multi,
            n_ccd=d.n,
            rejected_ccd=d.rejected,
            scan_e=d.u,
            scan_n=d.v,
            parallax_factor=d.pf,
            colour_factor=d.colour,
            centroid_al_mas=d.y,
            formal_mas=d.formal,
            sigma_mas=s.sigma,
            leverage=s.h,
            phase=(s.t / period) % 1.0,
            **frames
        )
    )
    return header, series


def process(root, out, meta, samples, shared, offline):
    limited = table(out, "expanded")
    limited = limited[limited.winner].set_index("source_id", verify_integrity=True)
    free = table(out, "combined").set_index("source_id", verify_integrity=True)
    catalog = orbit_table(root)
    jobs = []
    for _, targets, values, _ in merged(root, meta, samples, shared, offline):
        for t in targets.to_dict("records"):
            sid = t["source_id"]
            if sid in values:
                sample = values[sid]
                if sid in limited.index:
                    sample = with_known_orbit(sample, sid, catalog)
                jobs.append((t, sample))
    _, additional, _ = additional_jobs(root, out, 1)
    jobs.extend((t, sample) for _, t, sample, _, _ in additional)
    profiles, visits = [], []
    for t, sample in sorted(jobs, key=lambda pair: pair[0]["source_id"]):
        sid = t["source_id"]
        bounded = sid in limited.index
        row, obs = profile(t, sample, limited.loc[sid] if bounded else free.loc[sid], bounded)
        profiles.append(row)
        visits.append(obs)
    hosts = pd.DataFrame(profiles)
    result = pd.concat(visits, ignore_index=True)
    if (
        set(hosts.source_id) != set(limited.index) | set(free.index)
        or hosts.source_id.duplicated().any()
    ):
        raise ValueError("Incomplete series coverage")
    if result.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Repeated Gaia visit")
    hosts.to_csv(out / "astrometry_fits.csv", index=False, float_format="%.16g")
    result.to_csv(out / "astrometry.csv", index=False, float_format="%.16g")
    print("Transit profiles", len(hosts), len(result), int(result.n_ccd.sum()))


def validate(out):
    """Recover both fits by weighted least squares from the exported rows alone."""
    from epochs import EPOCH
    from search import null_design

    data = table(out, "astrometry")
    fits = table(out, "astrometry_fits").set_index("source_id", verify_integrity=True)
    chosen = pd.concat(
        [table(out, "companions"), table(out, "additional_sources")], ignore_index=True
    )
    chosen = chosen[(chosen.state == "search") & (chosen["sample"] != "mass-ratio control")]
    chosen = chosen.set_index("source_id", verify_integrity=True)
    limited = table(out, "expanded")
    limited = limited[limited.winner].set_index("source_id", verify_integrity=True)
    free = table(out, "combined").set_index("source_id", verify_integrity=True)
    if (
        data.duplicated(["source_id", "transit_id"]).any()
        or set(data.source_id) != set(fits.index)
        or set(fits.index) != set(chosen.index)
        or (len(fits), len(data), int(data.n_ccd.sum())) != (132, 7694, 66948)
    ):
        raise ValueError("Transit coverage")
    for sid, d in data.groupby("source_id"):
        row = fits.loc[sid]
        member = chosen.loc[sid]
        if (
            row.companion_id != member.companion_id
            or row.visits != len(d)
            or row.visits != member.visits
            or row.ccd != d.n_ccd.sum()
            or row.ccd != member.ccd
            or not d.tcb_days_j2010.is_monotonic_increasing
            or (member.choice == "single" and d.multipeak.any())
        ):
            raise ValueError("Inconsistent visit selection for " + sid)
        if sid in limited.index:
            ref = limited.loc[sid]
            check = [ref.grid_day, ref.score, ref.axis_mas]
            if row.search != "expanded" or row.window != ref.window or row.at_cap != ref.at_cap:
                raise ValueError("Expected expanded profile")
        else:
            ref = free.loc[sid]
            check = [ref.open_day, ref.open_score, ref.open_alpha_mas]
            if row.search != "open" or row.window != "short":
                raise ValueError("Expected unconstrained profile")
        np.testing.assert_allclose([row.grid_day, row.score, row.axis_mas], check, rtol=1.0e-7)
        d = d.rename(
            columns=dict(
                tcb_days_j2010="day",
                scan_e="u",
                scan_n="v",
                parallax_factor="pf",
                colour_factor="colour",
            )
        )
        np.testing.assert_array_equal(d.group7, 1 + blocks(d.day.to_numpy()))
        known = (
            (row.known_period_d, row.known_e, row.known_tp_d)
            if np.isfinite(row.known_period_d)
            else None
        )
        x = null_design(d, int(row.order), known)
        sigma = d.sigma_mas.to_numpy()
        a = x / sigma[:, None]
        al = d.centroid_al_mas.to_numpy()
        np.testing.assert_allclose(sigma, np.hypot(d.formal_mas, 0.2), rtol=1.0e-12)
        np.testing.assert_allclose(np.sum(a * np.linalg.pinv(a).T, axis=1), d.leverage, atol=1.0e-8)
        coef = np.array([row.cos_east_mas, row.sin_east_mas, row.cos_north_mas, row.sin_north_mas])
        phase = (d.day.to_numpy() - EPOCH) / row.grid_day
        c, s = np.cos(2 * np.pi * phase), np.sin(2 * np.pi * phase)
        orbital = d.u.to_numpy() * (coef[0] * c + coef[1] * s) + d.v.to_numpy() * (
            coef[2] * c + coef[3] * s
        )
        np.testing.assert_allclose(np.linalg.norm(coef.reshape(2, 2), 2), row.axis_mas, rtol=1.0e-8)
        np.testing.assert_allclose(np.sin(2 * np.pi * d.phase), s, atol=1.0e-9)
        np.testing.assert_allclose(orbital, d.orbital_al_mas, atol=1.0e-8)
        y = np.column_stack([al, al - orbital]) / sigma[:, None]
        beta, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
        if len(d) - rank != row.dof or rank != x.shape[1]:
            raise ValueError("Trial baseline rank")
        null, residual = (y - a @ beta).T
        gain = null ** 2 - residual ** 2
        np.testing.assert_allclose(
            [null * sigma, residual * sigma, (null - residual) * sigma, gain],
            [d.null_residual_mas, d.residual_mas, d.projected_orbit_mas, d.gain],
            rtol=1.0e-7,
            atol=1.0e-7,
        )
        chi = null @ null
        np.testing.assert_allclose(
            [chi, gain.sum(), score(gain.sum() / chi, row.dof)],
            [row.chi2, row.gain, row.score],
            rtol=1.0e-7,
            atol=1.0e-7,
        )
    return dict(
        sources=len(fits),
        mass_limited=len(limited),
        unrestricted=len(fits) - len(limited),
        transits=len(data),
        multi=int(data.multipeak.sum()),
        ccd=int(data.n_ccd.sum()),
    )
