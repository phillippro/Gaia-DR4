"""Fit the measured members of selected pairs together with a common distance.

Sky offsets, proper motions and colour factors are separate for each object.
Only the host of interest has a trial satellite. Comparison binaries can have
their own known orbit with four free sky coefficients. These are sensitivity
checks performed after looking at the survey, not a new discovery sample.
"""
import json

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from catalog import table
from download import DATALINK, get
from epochs import EPOCH, blocks, design, read_file, select
from followup import A16, A91, B16, B91, EB, WIDE, local, matched
from physical import capped_null, coefficients
from robust import fit_band
from search import Scan, dark_mass, orbit_xy, tail, wave
from survey import NOISE, SEED

CD = "2885863400350524160"
CD_A = "2885863400349980288"
EPOCH_JD = 2455197.5 + EPOCH
TURN = 2.0 * np.pi
LB = 1.550519768e-8
TDB0 = -6.55e-5
JD0 = 2443144.5003725


def reference(root, offline):
    url = (
        DATALINK
        + "?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&ID="
        + CD_A
        + "&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
    )
    return get(root, "cd_host", url, offline, [CD_A])


def periastron(day_tdb, p_tdb, e, theta):
    """Return TCB period and periastron offset given true anomaly at BJD_TDB."""
    f = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(theta / 2), np.sqrt(1 + e) * np.cos(theta / 2))
    mean = f - e * np.sin(f)
    bjd = day_tdb - p_tdb * mean / TURN
    tcb = JD0 + (bjd - JD0 - TDB0 / 86400.0) / (1 - LB)
    return p_tdb / (1 - LB), e, tcb - EPOCH_JD


def binary(catalog, sid):
    if sid == A16:
        m = catalog.loc[sid]
        return m.period, m.eccentricity, m.t_periastron
    if sid == EB:
        # Table 1 of arXiv:2510.14801. Superior conjunction is close
        # to periastron. Use the edge-on conjunction approximation here.
        return periastron(2457961.53520, 20.897782, 0.309, np.deg2rad(-90.0 + 89.9))
    return None


def components(a, b):
    """Return aligned indices, retaining unmatched observations in both series."""
    x, y = matched(a, b)
    lookup = lambda frame, pairs: pd.Index(frame.transit_id).get_indexer(pairs.transit_id)
    return lookup(a, x), lookup(b, y)


def matrix(a, b, order, other=None, scan=False, opposite=False):
    x = design(a, order, harmonics=scan)
    z = design(b, order, harmonics=scan)
    if other is not None:
        z = np.column_stack([z, wave(b, *other)])
    n, m = x.shape[1], z.shape[1]
    # Preserve the parallax at column 4. If requested, the quadratic
    # terms at columns 5 and 6 are equal in magnitude and opposite in sign.
    if opposite and order != 2:
        raise ValueError("Symmetric acceleration requires two quadratic terms")
    together = [4, 5, 6] if opposite else [4]
    result = np.zeros((len(a) + len(b), n + m - len(together)))
    result[: len(a), :n] = x
    result[len(a) :, n:] = np.delete(z, together, axis=1)
    result[len(a) :, 4] = z[:, 4]
    if opposite:
        result[len(a) :, 5:7] = -z[:, 5:7]
    return result


def joint(a, b, order, other=None, scan=False, rho=0.0, opposite=False):
    """Whiten the correlated pair at each matched visit in triangular form.

    Subtract a multiple of the reference from the target so that a target
    sky orbit still projects only on the target's own scan angle and time.
    """
    if not abs(rho) < 1:
        raise ValueError("Invalid correlation")
    a, b = a.reset_index(drop=True), b.reset_index(drop=True)
    i, j = components(a, b)
    x = matrix(a, b, order, other, scan, opposite)
    obs = pd.concat([a, b.assign(u=0.0, v=0.0)], ignore_index=True)
    if rho:
        l = j + len(a)
        amount = rho * obs.sigma.to_numpy()[i] / obs.sigma.to_numpy()[l]
        x[i] -= amount[:, None] * x[l]
        obs.loc[i, "y"] -= amount * obs.y.to_numpy()[l]
        obs.loc[i, "sigma"] *= np.sqrt(1.0 - rho * rho)
    k = np.argsort(obs.day.to_numpy(), kind="stable")
    s = Scan(obs.iloc[k].reset_index(drop=True), x[k], build=False)
    return s, len(i)


def outcomes(s, sid, n):
    for j, law in enumerate(NOISE):
        rng = np.random.default_rng([SEED, 804, int(sid), j])
        yield law, s.noise(rng, n, law)


def fit_target(t, a, b, p, orbit, n):
    sid = t.source_id
    options = [
        ("curvature", 2, False, 0.0, False),
        ("shared visit", 2, False, 0.4, False),
        ("scan harmonic", 2, True, 0.0, False),
    ]
    if sid == B91:
        options += [("opposite curvature", 2, False, 0.0, True), ("cubic", 3, False, 0.0, False)]
    else:
        options += [
            ("linear", 1, False, 0.0, False),
            ("linear + shared visit", 1, False, 0.4, False),
        ]
    for key, degree, harm, rho, equal in options:
        s, nmatch = joint(a, b, degree, orbit, harm, rho, equal)
        # Evaluate exactly the same frequency grid as the target alone.
        span = np.ptp(a.day.to_numpy())
        s.build(np.linspace(1.0 / 300, 1.0, int(np.ceil(5 * span * (1.0 - 1.0 / 300))) + 1))
        limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
        inv = coefficients(s)
        fixed = s.fixed(p)
        alt = local(s, p)
        plx0 = np.linalg.lstsq(s.w, s.data.y.to_numpy() / s.sigma, rcond=None)[0][4]
        row = dict(
            source_id=sid,
            name=t["name"],
            companion_id=t.companion_id,
            variant=key,
            nt=len(a),
            nr=len(b),
            matched=nmatch,
            groups=len(set(blocks(s.t))),
            ref_period=orbit[0] if orbit else None,
            rho=rho,
            df_null=s.df0,
            chi2_null=s.chi,
            plx_null=plx0,
            trial_d=p,
            gain_trial=fixed["gain"],
            axis_trial=fixed["alpha_mas"],
            local_d=alt["day"],
            local_axis=alt["alpha_mas"],
            local_gain=alt["gain"],
            local_plx=alt["parallax_fit"],
            local_dark_mj=dark_mass(
                alt["day"], alt["alpha_mas"], t.mass_for_sim_mj, alt["parallax_fit"]
            ),
            limited_d=s.period[j],
            limited_axis=min(s.alpha[j], limit[j]),
            at_cap=s.alpha[j] >= limit[j],
            limited_score=val,
            n_null=n,
        )
        for law, draws in outcomes(s, sid, n):
            row[law + "_source"] = tail(capped_null(s, inv, limit, draws), val)
        yield row
        print(
            "Paired astrometry",
            t["name"],
            key,
            round(row["limited_d"], 3),
            row["wild_source"],
            row["gaussian_source"],
            flush=True,
        )


def cd_template(s, plx):
    """One edge-on template using medians, not a joint posterior sample.

    See ../../cd-35-2722/results/fit.txt and the model in joint.py. Mean
    anomaly at BJD 2460400, in radians. Fit both sky directions freely, then
    integrate over the unknown position angle at the predicted amplitude.
    """
    period, k, e, w, mean = 171.496595, 343.467901, 0.376977715, 3.44669769, 4.65106499
    tp = 2460400.0 - mean * period / TURN
    orbit = periastron(tp, period, e, 0.0)
    x, y = orbit_xy(s.t + EPOCH, *orbit)
    vector = x * np.cos(w) - y * np.sin(w)
    a = plx * k * period * 86400 * np.sqrt(1 - e * e) / (TURN * 149597870700.0)
    return period, a, vector[:, None] * s.data[["u", "v"]].to_numpy() / s.sigma[:, None]


def direction(angle):
    return np.array([np.cos(angle), np.sin(angle)])


def targeted(s, plx, n):
    period, axis, w = cd_template(s, plx)
    h = s.resid(w)
    q, r = np.linalg.qr(h)
    if np.linalg.cond(r) > 1.0e5:
        raise ArithmeticError("Degenerate edge-on orbit")
    free = np.linalg.solve(r, q.T @ s.z)
    obs = np.sum((q.T @ s.z) ** 2) / s.chi
    angles = np.linspace(0.0, TURN, 8192, endpoint=False)
    coord = axis * r @ direction(angles)
    gain = 2.0 * ((q.T @ s.z) @ coord) - np.sum(coord ** 2, axis=0)
    loglike = -0.5 * s.df0 * np.log1p(-gain / s.chi)
    transfer = dict(
        day=period,
        expected_mas=axis,
        angle_averaged_ratio=np.exp(logsumexp(loglike) - np.log(len(angles))),
        df_null=s.df0,
        chi2_null=s.chi,
        best_gain_at_expected=np.max(gain),
        free_axis_mas=np.linalg.norm(free),
        free_gain=obs * s.chi,
        n_sim=n,
    )
    injected = h @ (axis * direction(np.random.default_rng([SEED, 390]).uniform(0.0, TURN, n)))

    def test(raw):
        z = s.resid(raw)
        return np.sum((q.T @ z) ** 2, axis=0) / np.sum(z * z, axis=0)

    for law, draws in outcomes(s, CD, n):
        null = test(draws)
        transfer[law + "_fixed_tail"] = tail(null, obs)
        cut = np.quantile(null, 0.99, method="higher")
        # Same noise realisations with and without an injected orbit.
        transfer[law + "_recovered"] = int(np.count_nonzero(test(draws + injected) > cut))
        transfer[law + "_null_exceed"] = int(np.count_nonzero(null > cut))
    return transfer


def conditional_cd(a, b, plx, degree, n_quad=96, angle_count=2048):
    """Share only parallax, analytically marginalising separate noise scales.

    With all linear terms but parallax projected out, the parallax posterior
    for the reference is Student t. Use Gauss-Legendre nodes in its CDF.
    Marginalise the target's own scale with the same log-flat prior.
    """
    from scipy.stats import t as student

    def prepare(v):
        x = np.delete(design(v, degree), 4, axis=1)
        s = Scan(v, x, build=False)
        f = s.resid(v.pf.to_numpy() / s.sigma)
        center = (s.z @ f) / (f @ f)
        chi = np.sum((s.z - f * center) ** 2)
        df = s.df0 - 1
        width = np.sqrt((chi / df) / (f @ f))
        return s, f, center, width, np.sqrt(chi / df)

    s, p, center, err, scale = prepare(a)
    companion, _, mean, width, scale_a = prepare(b)
    nodes, weight = np.polynomial.legendre.leggauss(n_quad)
    distance = mean + width * student.ppf((1 + nodes) * 0.5, companion.df0 - 1)
    y = s.z[None, :] - distance[:, None] * p[None, :]
    period, axis, w = cd_template(s, plx)
    phase = direction(TURN * np.arange(angle_count) / angle_count)
    orbit = axis * s.resid(w) @ phase
    # This is a diagnostic at the adopted fixed angular amplitude.
    rss = np.sum(y * y, axis=1)[:, None]
    rss1 = rss + np.sum(orbit ** 2, axis=0) - 2 * y @ orbit
    f0 = logsumexp(np.log(weight / 2.0)[:, None] - 0.5 * s.df0 * np.log(rss))
    f1 = logsumexp(np.log(weight / 2.0)[:, None] - 0.5 * s.df0 * np.log(rss1)) - np.log(angle_count)
    return dict(
        source_id=CD,
        companion_id=CD_A,
        order=degree,
        nt=len(a),
        nr=len(b),
        plx_b=center,
        plx_b_scale=err,
        plx_a=mean,
        plx_a_scale=width,
        factor_b=scale,
        factor_a=scale_a,
        day=period,
        expected_mas=axis,
        n_node=angle_count,
        n_quad=n_quad,
        separate_ratio=np.exp(f1 - f0),
    )


def cd(a, b, t, n):
    for key, order, rho, solo in [
        ("B only", 1, 0.0, True),
        ("B only curvature", 2, 0.0, True),
        ("pair", 1, 0.0, False),
        ("pair curvature", 2, 0.0, False),
        ("pair shared visit", 2, 0.4, False),
        ("relative scale", 2, 0.0, False),
    ]:
        factor = 1.0
        if solo:
            s = Scan(a, design(a, order), build=False)
            pairs = 0
        else:
            if key == "relative scale":
                factor = (
                    Scan(a, design(a, order), build=False).scale
                    / Scan(b, design(b, order), build=False).scale
                )
            s, pairs = joint(a.assign(sigma=a.sigma * factor), b, order, rho=rho)
        plx0 = np.linalg.lstsq(s.w, s.data.y.to_numpy() / s.sigma, rcond=None)[0][4]
        yield dict(
            source_id=CD,
            companion_id=CD_A,
            variant=key,
            nt=len(a),
            nr=0 if solo else len(b),
            matched=pairs,
            rho=rho,
            relative_noise=factor,
            plx_null=plx0,
            plx_scale=t.parallax_other,
            **targeted(s, t.parallax_other, n)
        )


def run_cd(root, out, meta, visits, offline, n):
    (out / "pair_provenance.json").write_text(
        json.dumps([reference(root, offline)], indent=2) + "\n"
    )
    m = meta.set_index("source_id", drop=False)
    a = select(visits[visits.source_id == CD], 2)[0]
    b = select(read_file(root / "cd_host.csv")[0].sort_values("day"), 2)[0]
    if len(a) != 16 or int(a.n.sum()) != 143 or len(b) != 84:
        raise ValueError("Check CD-35 visits")
    data = list(cd(a, b, m.loc[CD], n))
    separate = [
        conditional_cd(a, b, m.loc[CD].parallax_other, degree, count)
        for degree in (1, 2)
        for count in (96, 384)
    ]
    pd.DataFrame(separate).to_csv(out / "cd_scales.csv", index=False, float_format="%.10g")
    pd.DataFrame(data).to_csv(out / "cd_check.csv", index=False, float_format="%.10g")


def run(out, meta, samples, catalog, n):
    m = meta.set_index("source_id", drop=False)
    anchors = table(out, "followup_details").set_index("source_id")
    rows = []
    for sid, ref in [(WIDE, EB), (B16, A16), (B91, A91)]:
        if m.loc[sid].companion_id != ref:
            raise ValueError("Unexpected comparison star")
        rows.extend(
            fit_target(
                m.loc[sid],
                samples[sid][0],
                samples[ref][0],
                anchors.loc[sid].day,
                binary(catalog, ref),
                n,
            )
        )
    pd.DataFrame(rows).to_csv(out / "pair_checks.csv", index=False, float_format="%.10g")
