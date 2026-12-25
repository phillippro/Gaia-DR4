"""Independent quality and orbit checks of the spectral sample's long feature."""
import json

import numpy as np
import pandas as pd

from catalog import sep, table
from download import chunks, epochs, get, grouped_epochs, tap
from epochs import blocks, design, read_file, select
from fields import nearest
from followup import blocked_prediction, differential
from search import Scan, angular, dark_mass, reflex, wave

J17 = "4111704752338441856"
PRIMARY = "4111704752334176384"
QUERIES = {
    "ref1726": "SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,parallax,astrometric_n_good_obs_al FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',261.668791,-22.631661,0.08)) AND phot_g_mean_mag BETWEEN 18.754 AND 20.254 AND ruwe BETWEEN 0.7 AND 1.25 AND parallax IS NOT NULL AND ipd_frac_multi_peak<=2 AND astrometric_n_good_obs_al>=200",
    "near1726": "SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,astrometric_n_good_obs_al,visibility_periods_used,b FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',261.668791,-22.631661,0.00555556))",
    "mass1726": "SELECT * FROM gaiadr4.nss_masses WHERE source_id IN (4111704752334176384,4111704752338441856)",
}


def controls(root):
    a = table(root, "ref1726")
    a["separation"] = sep(a.ra, a.dec, 261.668791, -22.631661)
    a["colour"] = a.phot_g_mean_mag - a.phot_rp_mean_mag
    a = a[(a.source_id != J17) & (a.separation > 30) & a.colour.notna()].copy()
    a["metric"] = (
        (a.separation / 140.0) ** 2
        + ((a.colour - 1.996) / 0.5) ** 2
        + ((a.phot_g_mean_mag - 19.504) / 0.65) ** 2
    )
    return a.sort_values(["metric", "source_id"]).head(16).reset_index(drop=True)


def batches(root):
    return {f"ref17_epoch{i}": v for i, v in enumerate(chunks(list(controls(root).source_id), 8))}


def source(root):
    """Independent astrometry of the XP object and the 100.56 d binary."""
    d = read_file(root / "epoch_xp2.csv")[0]
    x, how = select(d[d.source_id == J17], 2)
    h, how2 = select(d[d.source_id == PRIMARY], 2)
    if (how, how2) != ("single", "single"):
        raise ValueError("Check peak flags")
    c = table(root, "xp_orbits")
    q = c[(c.source_id == PRIMARY) & (c.solution_type == "Orbital")].iloc[0]
    return x, h, (q.period, q.eccentricity, q.t_periastron), q.parallax


def detrend(v, order=2, fixed=None):
    w = design(v, order)
    if fixed is not None:
        v = v.assign(y=v.y - fixed * v.pf)
        w = np.delete(w, 4, axis=1)
    return v, w


def extended(d, x, upper, oversample=100):
    return Scan(d, x, low=300.0, high=upper, oversample=oversample)


def best(s):
    return s.refine(int(s.stat.argmax()))


def gridvariant(label, s, p, plx):
    f = s.fixed(p)
    g = best(s)
    return dict(
        variant=label,
        n=len(s.t),
        null_rms_mas=s.rms,
        trial_d=p,
        gain_at_trial=f["gain"],
        score_at_trial=f["score"],
        axis_at_trial=f["alpha_mas"],
        day=g["day"],
        score=g["score"],
        gain=g["gain"],
        alpha_mas=g["alpha_mas"],
        rms_mas=g["rms_mas"],
        dark_for_50_mj=dark_mass(g["day"], g["alpha_mas"], 50.0, plx),
    )


def field(root, d, p):
    observations = pd.concat([read_file(root / (k + ".csv"))[0] for k in batches(root)])
    stars = controls(root)
    rows, shifts = [], []
    for r in stars.itertuples():
        c, status = select(
            observations[observations.source_id == r.source_id].sort_values("day"), 2
        )
        entry = dict(
            source_id=r.source_id,
            n=len(c),
            choice=status,
            g=r.phot_g_mean_mag,
            colour=r.colour,
            sep_arcsec=r.separation,
            matched=0,
        )
        if status == "single":
            s = Scan(c, design(c), build=False)
            f = s.fixed(p)
            a, b = nearest(d, c)
            v = np.full(len(d), np.nan)
            v[a] = s.z[b] * s.sigma[b]
            shifts.append(v)
            entry.update(matched=len(a), fixed_score=f["score"], fixed_alpha_mas=f["alpha_mas"])
        rows.append(entry)
    m = np.array(shifts)
    count = np.isfinite(m).sum(axis=0)
    ok = count >= 5
    common = np.nanmedian(m[:, ok], axis=0)
    sigma = 1.2533 * 1.4826 * np.nanmedian(np.abs(m[:, ok] - common), axis=0) / np.sqrt(count[ok])
    v = d.loc[ok]
    return pd.DataFrame(rows), v, v.assign(y=v.y - common, sigma=np.hypot(v.sigma, sigma)), common


def photometry(root, d, p, draws):
    from photometry import periodic

    u = table(root, "flux1726")
    m = d.merge(u, on=["source_id", "transit_id"], validate="one_to_one")
    result, variants = [], []
    for band in ("g", "rp"):
        v = m[(m[band + "_flux"] > 0) & (m[band + "_flux_error"] > 0)].copy()
        if band == "g":
            v = v[v.g_n_obs >= 4]
        if len(v) < 20:
            continue
        level = np.median(v[band + "_flux"])
        flux = v[band + "_flux"].to_numpy() / level - 1.0
        err = v[band + "_flux_error"].to_numpy() / level
        err = np.maximum(err, 0.5 * np.median(err))
        mad = 1.4826 * np.median(abs(flux))
        bad = abs(flux) > 5 * max(mad, np.median(err))
        terms = np.column_stack([flux, v.u * flux, v.v * flux])
        variants.extend(
            [
                (band + " matched", v, design(v)),
                (band + " flux terms", v, np.column_stack([design(v), terms])),
                (band + " trimmed", v.loc[~bad], design(v.loc[~bad])),
            ]
        )
        for ep in (p, 4.663410491, 100.559489604):
            amp, gain, fap = periodic(v, flux, err, ep, draws, int(J17))
            result.append(
                dict(
                    source_id=J17,
                    band=band,
                    day=ep,
                    n=len(v),
                    n_extreme=bad.sum(),
                    mad_fraction=mad,
                    amplitude_fraction=amp,
                    flux_power=gain,
                    grouped_fixed_fap=fap,
                    n_null=draws,
                )
            )
    return pd.DataFrame(result), variants


def instrument(root, d):
    from download import rows
    from epochs import af

    original = {r["transit_id"]: r for r in rows(root / "epoch_xp2.csv") if r["source_id"] == J17}
    cal = []
    y = [[], []]
    for tid in d.transit_id:
        r = original[tid]
        g, z = map(float, (r["ac_rate"], r["zeta"]))
        cal.append([1.0, g, z, g * z])
        a = af(r["centroid_pos_al"])
        h = af(r["centroid_pos_error_al"])
        mask = af(r["used_by_agis_al"], True) & np.isfinite(a) & np.isfinite(h) & (h > 0)
        mask &= abs(a - np.median(a[mask])) <= 5 * np.hypot(h, np.median(h[mask]))
        for l, side in enumerate([np.arange(9) < 4, np.arange(9) > 4]):
            ok = side & mask
            y[l].append(np.average(a[ok], weights=h[ok] ** -2) if ok.sum() >= 2 else np.nan)
    valid = np.isfinite(y).all(axis=0)
    return np.column_stack([design(d), cal]), [d.assign(y=f).loc[valid] for f in y]


def crowded(root, d):
    from epochs import EPOCH, YEAR

    a = table(root, "near1726")
    star = a[a.source_id == J17].iloc[0]
    x = a[a.source_id != J17].copy()
    x["sep_arcsec"] = sep(x.ra, x.dec, star.ra, star.dec)
    x = x.sort_values("sep_arcsec")
    # Only a projected geometry diagnostic. Relative motion for objects
    # with missing proper motion assumes a stationary background.
    ref = x.iloc[0]
    dt = (d.day.to_numpy() - EPOCH) / YEAR
    ra = (ref.ra - star.ra) * 3600.0 * np.cos(np.deg2rad(star.dec))
    dec = (ref.dec - star.dec) * 3600.0
    east = ra + dt * (np.nan_to_num(ref.pmra) - star.pmra) / 1000.0
    north = dec + dt * (np.nan_to_num(ref.pmdec) - star.pmdec) / 1000.0
    al = east * d.u.to_numpy() + north * d.v.to_numpy()
    ac = -east * d.v.to_numpy() + north * d.u.to_numpy()
    return (
        x[
            [
                "source_id",
                "sep_arcsec",
                "phot_g_mean_mag",
                "phot_rp_mean_mag",
                "parallax",
                "pmra",
                "pmdec",
                "ruwe",
                "ipd_frac_multi_peak",
            ]
        ],
        al,
        ac,
    )


def files(root, offline=True):
    result = [get(root, k, tap(q), offline) for k, q in QUERIES.items()]
    url = epochs([J17]).replace("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY")
    result.append(get(root, "flux1726", url, offline, [J17]))
    for k, ids in batches(root).items():
        url = (grouped_epochs if k.endswith("0") else epochs)(ids)
        result.append(get(root, k, url, offline, ids))
    return result


def mass_range(s, p, plx):
    """Circular, dark companion at the same distance as the bright pair.

    At fixed period a saturated cap is largest at M=13/0.30. Above that
    mass m is fixed and the reflex amplitude decreases as (M+m)^(-2/3).
    Below the break m=0.30 M and the amplitude grows as M^(1/3).
    """
    from scipy.optimize import minimize

    from conditional import rv_scale
    from harmonics import geometry, likelihood, parameters

    bestfit = best(s)
    center = bestfit["day"]
    angle = bestfit["alpha_mas"]
    beta = np.array([bestfit[k] for k in ("cos_E", "sin_E", "cos_N", "sin_N")])
    bounds = [
        (1.0 - s.span / center, s.span * (1 / 300.0 - 1 / center)),
        (0.0, 1.0),
        (-1.0, 1.0),
        (None, None),
        (None, None),
    ]
    result = []
    for host in [13.0, 25.0, 13.0 / 0.30, 50.0, 75.0]:
        limit = min(13.0, 0.30 * host)
        inferred = dark_mass(center, angle, host, plx)
        models = []
        # Optimise all five circular parameters. The radial shrinkage used
        # in the broad survey supplies starts only in this follow-up.
        for period in [*np.geomspace(300.0, s.span, 16), p, center]:
            seed = s.fixed(period)
            axis, c, node, phase = geometry([seed[k] for k in ("cos_E", "sin_E", "cos_N", "sin_N")])
            z0 = [
                s.span * (1.0 / period - 1.0 / center),
                min(1.0, axis / reflex(period, limit, host, plx)),
                np.clip(c, -1, 1),
                node,
                phase,
            ]
            trial = minimize(
                likelihood,
                z0,
                args=(s, center, host, plx),
                jac=True,
                method="L-BFGS-B",
                bounds=bounds,
                options={"ftol": 1e-12, "maxiter": 500, "maxls": 50},
            )
            if trial.success:
                models.append(trial)
        if not models:
            raise ArithmeticError("Bounded fit did not converge")
        opt = min(models, key=lambda trial: trial.fun)
        period, _, _, _, size = parameters(opt.x, s, center, host, plx)
        chi = s.chi - bestfit["gain"]
        result.append(
            dict(
                primary_parallax_mas=plx,
                assumed_mj=host,
                day=center,
                alpha_mas=angle,
                implied_mj=inferred,
                q=inferred / host,
                relative_mas=angle * (host + inferred) / inferred,
                rv_kms=rv_scale(beta, center, plx)[0],
                cap_mj=limit,
                cap_at_free_p_mas=reflex(center, limit, host, plx),
                capped_day=period,
                capped_alpha_mas=size,
                capped_mj=dark_mass(period, size, host, plx),
                chi2_free=chi,
                chi2_capped=2 * opt.fun,
                delta_chi2=2 * opt.fun - chi,
            )
        )
    return pd.DataFrame(result)


def kepler(label, s, p, plx, free_parallax):
    """Multiple phase starts. Profile the four linear orbit columns exactly."""
    from scipy.optimize import least_squares

    def residual(z):
        w = wave(s.data, z[0], z[1], z[0] * z[2]) / s.sigma[:, None]
        w = s.resid(w)
        return s.z - w @ np.linalg.lstsq(w, s.z, rcond=None)[0]

    results = []
    for period in np.array([0.8, 1.0, 1.2]) * p:
        for phase in np.arange(8) / 8.0:
            opt = least_squares(
                residual,
                [period, 0.4, phase],
                x_scale=[period * 0.1, 0.15, 0.1],
                bounds=([300.0, 0.0, -1.0], [s.span, 0.9, 2.0]),
                ftol=1.0e-10,
                gtol=1.0e-10,
                xtol=1.0e-10,
            )
            if opt.success:
                results.append(opt)
    if not results:
        raise ArithmeticError("Kepler fit did not converge")
    period, e, phase = min(results, key=lambda a: a.cost).x
    tp = period * (phase % 1.0)
    t = s.fixed(period, e, tp)
    c = [t[k] for k in ("cos_E", "sin_E", "cos_N", "sin_N")]
    size = angular(c)[0]
    return dict(
        variant=label,
        period=period,
        ecc=e,
        tp=tp,
        axis_mas=size,
        plx_mas=t["parallax_fit"] if free_parallax else plx,
        fit_parallax=free_parallax,
        assumed_plx=plx,
        dark_for_50_mj=dark_mass(period, size, 50.0, plx),
        chi2=s.chi - t["gain"],
        chi2_circ=s.chi - best(s)["gain"],
        rms_mas=t["rms_mas"],
        boundary=e > 0.8999 or abs(period - 300) < 0.1 or abs(period - s.span) < 0.1,
        n_converged=len(results),
        **dict(zip(["A", "F", "B", "G"], c)),
    )


def deletions(d, s, after, p, plx):
    """Predict held-out visits and record the strongest peak after each cut."""
    result = []
    visit_gain = s.z ** 2 - after.z ** 2
    for yearly in [False, True]:
        group = (
            np.floor(2010 + d.day.to_numpy() / 365.25).astype(int)
            if yearly
            else blocks(d.day.to_numpy())
        )
        pred = blocked_prediction(d, p, yearly)
        cuts = [([row["group"]], row) for row in pred]
        if not yearly:
            top = np.argsort(-np.bincount(group, weights=visit_gain))[:2]
            cuts.append((sorted(top), {}))
        for deleted, row in cuts:
            out = np.isin(group, deleted)
            remaining = d.loc[~out]
            trial = extended(remaining, design(remaining), s.span)
            rec = gridvariant("year" if yearly else "group", trial, p, plx)
            result.append(
                dict(
                    **rec,
                    deleted="+".join(map(str, deleted)),
                    n_held=out.sum(),
                    full_gain=visit_gain[out].sum(),
                    prediction_gain=row.get("gain", np.nan),
                )
            )
    return pd.DataFrame(result)


def process(root, out, offline, draws=9999):
    from conditional import local_trials
    from long_checks import short_residual

    def save(name, data):
        pd.DataFrame(data).to_csv(
            out / ("j1726_" + name + ".csv"), index=False, float_format="%.10g"
        )

    manifest = files(root, offline)
    (out / "j1726_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
    d, h, o, plx = source(root)
    span = np.ptp(d.day.to_numpy())
    x = design(d)
    s = extended(d, x, span)
    solution = best(s)
    p = solution["day"]
    print("Refined long peak", p, solution["alpha_mas"], flush=True)
    after = Scan(d, np.column_stack([x, wave(d, p)]), build=False)
    theta = np.arctan2(d.u, d.v)
    scan = np.column_stack([design(d, harmonics=True), np.sin(5 * theta), np.cos(5 * theta)])
    other, xd = differential(d, h, o)
    ref, v, cal, common = field(root, d, p)
    save("controls", ref)
    flux, variants = photometry(root, d, p, draws)
    save("photometry", flux)
    neighbours, al, ac = crowded(root, d)
    save("neighbours", neighbours)
    inst, splits = instrument(root, d)
    equal = d.assign(sigma=np.median(d.sigma))
    variants = [
        ("quadratic", d, x),
        ("linear", *detrend(d, 1)),
        ("cubic", *detrend(d, 3)),
        ("fixed parallax", *detrend(d, fixed=plx)),
        ("linear fixed parallax", *detrend(d, 1, plx)),
        ("scan 3", d, design(d, harmonics=True)),
        ("scan 3+5", d, scan),
        ("instrument", d, inst),
        ("no colour", d, design(d, colour=False)),
        ("equal weights", equal, x),
        ("fast harmonic", d, np.column_stack([x, wave(d, 4.663410491)])),
        ("primary", h, np.column_stack([design(h), wave(h, *o)])),
        ("difference", other, xd),
        ("difference shared parallax", other, np.delete(xd, 4, axis=1)),
        ("difference shared parallax linear", other, np.delete(xd, [4, 5, 6], axis=1)),
        ("field matched", v, design(v)),
        ("field corrected", cal, design(cal)),
        ("field+instrument", cal, instrument(root, cal)[0]),
        ("AF1-4", splits[0], design(splits[0])),
        ("AF6-9", splits[1], design(splits[1])),
        *variants,
    ]
    # A proximity check, not a reconstruction of spacecraft windowing.
    for axis, projected, cut in [("AL", al, 0.36), ("AC", ac, 1.05)]:
        keep = np.abs(projected) >= cut
        if keep.sum() >= 20 and not keep.all():
            data = d.loc[keep]
            variants.append((f"neighbour {axis} cut", data, design(data)))
    rows, profiles = [], []
    eccentric = []
    for label, data, mat in variants:
        scan0 = extended(data, mat, span)
        rec = gridvariant(label, scan0, p, plx)
        rec["parallax_mas"] = (
            best(scan0)["parallax_fit"]
            if ("fixed parallax" not in label and not label.startswith("difference"))
            else np.nan
        )
        rows.append(rec)
        profiles.append(
            pd.DataFrame(
                dict(
                    variant=label,
                    day=scan0.period,
                    score=scan0.stat,
                    alpha_mas=scan0.alpha,
                    gain=scan0.gain,
                )
            )
        )
        if label in [
            "quadratic",
            "linear",
            "fixed parallax",
            "linear fixed parallax",
            "scan 3+5",
            "field+instrument",
        ]:
            eccentric.append(kepler(label, scan0, rec["day"], plx, "fixed parallax" not in label))
    save("checks", rows)
    save("profiles", pd.concat(profiles))
    save("eccentric", eccentric)
    shifts = pd.Series(common, index=v.index).reindex(d.index).to_numpy()
    vis = d[["source_id", "transit_id", "day", "sigma", "n", "u", "v", "pf", "colour"]].copy()
    vis["since_j2017_5"] = s.t
    vis["year"] = 2017.5 + s.t / 365.25
    vis["group"] = blocks(s.t)
    vis["neighbour_al_arcsec"] = al
    vis["neighbour_ac_arcsec"] = ac
    vis["field_mas"] = shifts
    vis["null_mas"] = s.z * s.sigma
    vis["orbit_mas"] = (s.z - after.z) * s.sigma
    vis["residual_mas"] = after.z * s.sigma
    vis["gain"] = s.z ** 2 - after.z ** 2
    vals = table(root, "flux1726")
    vis = vis.merge(
        vals[["transit_id", "source_id", "g_flux", "rp_flux", "g_flux_error", "rp_flux_error"]],
        on=["source_id", "transit_id"],
        validate="one_to_one",
    )
    save("visits", vis)
    save("delete", deletions(d, s, after, p, plx))
    save("mass", mass_range(extended(*detrend(d, fixed=plx), span), p, plx))
    save("conditional", local_trials(d, x, p, 50.0, plx, J17, min(draws, 4999), long_max=span))
    groups = blocks(d.day.to_numpy())
    shared = (min(int(J17), int(PRIMARY)), groups, groups.max() + 1)
    result = short_residual(d, p, J17, shared, draws)
    fast = 4.663410491
    save(
        "residual",
        [
            dict(
                source_id=J17,
                assumed_plx=plx,
                **solution,
                before_fast=s.fixed(fast)["score"],
                after_fast=after.fixed(fast)["score"],
                n_null=draws,
                **result,
            )
        ],
    )
    print("J1726 residual search", result, flush=True)
