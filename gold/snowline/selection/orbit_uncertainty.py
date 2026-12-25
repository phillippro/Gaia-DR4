"""One joint orbit draw per star per survey. Repeated draws never increase the number of hosts."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from audit import GROUPS, OUTPUT, P0, band, groups, log_radius, write
from dr4_epochs import DIRECT
from frames import INPUT, candidates, require
from overlap import invert
from peaks import multiple_modes
from scaling import align, point


def data(folder):
    a = candidates().set_index("source_id").sort_index()
    r = pd.read_parquet(folder / "target_real.parquet").set_index("source_id")
    assess = pd.read_csv(folder / "profile.tsv", sep="\t", index_col="source_id")
    a = a.join(r[["parallax_bias_mas", "lp_ess", "lp_P_50", "period_days"]]).join(assess)
    require(len(a) == 461 and a.profile_ess.gt(0).all(), "Missing profile")
    keep = a.period_days > 1000
    require(
        keep.sum() == 361 and np.allclose(a.lp_ess[keep], a.profile_ess[keep], rtol=1e-5),
        "Profile ESS mismatch",
    )
    d = pd.read_parquet(folder / "draws.parquet")
    require(
        d.groupby("source_id").size().eq(2048).all()
        and np.array_equal(d.source_id.to_numpy(), np.repeat(a.index.to_numpy(), 2048))
        and np.array_equal(d.draw, np.tile(np.arange(2048), len(a))),
        "Missing or misordered profile samples",
    )
    p, e, plx, amp, fm = [
        d[k].to_numpy().reshape(len(a), -1)
        for k in ["days", "e", "parallax_mas", "a0_mas", "mass_function_msun"]
    ]
    require(
        np.all((e >= 0) & (e < 1)) and np.all(plx > 0) and np.all(fm > 0), "Orbit outside support"
    )
    np.testing.assert_allclose(fm, (amp / plx) ** 3 / (p / 365.25) ** 2, rtol=1e-10)
    return a, p, e, plx, fm


def summaries(a, p, e, fm, dest):
    host = a.host_msun.to_numpy()[:, None]
    companion = invert(fm, host)
    k = (companion >= 5) & (companion < 20)
    region = band(p, host, companion)
    fixed = np.abs(2.0 / 3 * np.log10(p / P0)) < 0.075
    original = band(a.days, a.host_msun, a.mass_mj)
    rows = pd.DataFrame(
        dict(
            source_id=a.index,
            group=groups(a.host_msun),
            days=a.days.to_numpy(),
            mass_mj=a.mass_mj.to_numpy(),
            initial=original,
            extended=a.period_days.to_numpy() <= 1000,
            n_proposals=a.profile_n.to_numpy(),
            ess=a.profile_ess.to_numpy(),
            dchi2=a.profile_dchi2.to_numpy(),
            prob_mass=k.mean(axis=1),
            prob_fixed=fixed.mean(axis=1),
            prob_same=(region == original[:, None]).mean(axis=1),
            prob_period_5pct=(abs(p / a.days.to_numpy()[:, None] - 1) <= 0.05).mean(axis=1),
        )
    )
    for key, x in [("P", p), ("m", companion), ("e", e)]:
        for q in [16, 50, 84]:
            rows[key + str(q)] = np.percentile(x, q, axis=1)
    rows["median_shift_native"] = rows.P50 / a.lp_P_50.to_numpy() - 1
    for name in ("below", "inner", "centre", "outer", "above"):
        rows["prob_" + name] = (region == name).mean(axis=1)
        rows["joint_" + name] = ((region == name) & k).mean(axis=1)
    write(rows, "orbit_profiles", dest)
    summary = []
    for name in ["all", *GROUPS, "native_long", "extended_short"]:
        if name == "all":
            v = rows
        elif name == "native_long":
            v = rows[~rows.extended]
        elif name == "extended_short":
            v = rows[rows.extended]
        else:
            v = rows[rows.group == name]
        summary.append(
            dict(
                subset=name,
                n=len(v),
                ess_min=v.ess.min(),
                ess_median=v.ess.median(),
                below_300=int((v.ess < 300).sum()),
                median_native_P_difference=v.median_shift_native.abs().dropna().median()
                if v.median_shift_native.notna().any()
                else np.nan,
                p5=v.prob_period_5pct.mean(),
                unchanged=v.prob_same.sum(),
                mass_in=v.prob_mass.sum(),
                mass_cross_half=(v.prob_mass < 0.5).sum(),
                initial_centre=v.initial.eq("centre").sum(),
                centre=v.prob_centre.sum(),
                inner=v.prob_inner.sum(),
                outer=v.prob_outer.sum(),
                fixed=v.prob_fixed.sum(),
                central_and_mass=v.joint_centre.sum(),
                outer_and_mass=v.joint_outer.sum(),
            )
        )
    write(summary, "orbit_membership", dest)
    print(pd.DataFrame(summary).to_string(index=False), flush=True)


def resample(case, rep, a, p, plx, fm, seed, *, pool=False, mass_errors=False):
    # Posterior draws are aligned across all parameters within each source.
    rng = np.random.default_rng(seed)
    n, m = p.shape
    idstar = np.arange(n)
    prior_log = case == "log_prior"
    boot = case != "orbits"
    if prior_log:
        # A uniform frequency prior can be reweighted to a uniform log-period prior by P.
        v = np.cumsum(p, axis=1)
        v /= v[:, -1:]
        u = rng.random((n, rep))
        j = np.array([np.searchsorted(z, w) for z, w in zip(v, u)]).T
    else:
        j = rng.integers(0, m, size=(rep, n))
    if case == "fixed_short":
        param = a.period_days.to_numpy() <= (1000.0)
    cmd = pd.read_csv(INPUT / "dwarf_G.csv").sort_values("m_msun")
    h = a.host_msun.to_numpy()
    group = groups(h)
    start = point((a[a.original] if pool else a).reset_index())[0]
    rows = []
    for offset in range(0, rep, 100):
        part = j[offset : offset + 100]
        period = p[idstar, part]
        function = fm[idstar, part]
        stellar = np.broadcast_to(h, period.shape).copy()
        if mass_errors:
            # Approximation using the reported lower and upper 68% mass limits.
            # Perturb log M on each side of the central value separately.
            noise = rng.standard_normal(period.shape)
            lo = np.log(h / a.mass_flame_lower.to_numpy())
            hi = np.log(a.mass_flame_upper.to_numpy() / h)
            require((lo >= 0).all() and (hi >= 0).all(), "Invalid stellar mass bracket")
            stellar *= np.exp(noise * np.where(noise < 0, lo, hi))
        elif case == "stellar_10pct":
            stellar *= np.exp(0.10 * rng.standard_normal(period.shape))
        elif case == "parallax_cmd":
            # Update the G-only estimate with each sampled bias-corrected distance.
            mg = a.g.to_numpy() + 5 * np.log10(plx[idstar, part] / 100)
            stellar = np.interp(mg, cmd.M_G_monotone.to_numpy()[::-1], cmd.m_msun.to_numpy()[::-1])
        mass = invert(function, stellar)
        if case == "fixed_short":
            period[:, param] = a.days.to_numpy()[param]
            mass[:, param] = a.mass_mj.to_numpy()[param]
        w = np.ones_like(period)
        if pool or case in ("mass_recut", "stellar_10pct", "parallax_cmd"):
            w = ((mass >= 5) & (mass < 20) & (stellar >= 0.6) & (stellar <= 1.4)).astype(float)
        count = w.sum(axis=1)
        extra = []
        if pool:
            was = a.original.to_numpy()
            join = w[:, ~was].sum(1)
            left = was.sum() - w[:, was].sum(1)
            require(np.array_equal(was.sum() + join - left, count), "Missing entrants")
            extra = [join, left]
        if boot:
            for z in w:
                z[:] = rng.multinomial(int(z.sum()), z / z.sum())
        lx = np.log10(stellar)
        ly = log_radius(period, stellar, mass) + np.log10(2.7)
        co = align(lx, ly, w, start)
        for k in np.flatnonzero(co[:, 2] > 1.0e-5):
            ix = np.repeat(idstar, w[k].astype(int))
            d = pd.DataFrame(
                dict(days=period[k, ix], mass_mj=mass[k, ix], host_msun=stellar[k, ix])
            )
            co[k, :2] = point(d)[0]
        require(np.isfinite(co).all(), "Unstable alignments")
        bins = np.searchsorted([0.8, 1.0], stellar, side="right")
        centre = band(period, stellar, mass) == "centre"
        fixed = np.abs(2.0 / 3 * np.log10(period / P0)) < 0.075
        modes = [multiple_modes(period, w * (bins == g)) for g in range(3)]
        rows.append(
            np.column_stack(
                [
                    co[:, 0],
                    10 ** co[:, 1],
                    count,
                    *modes,
                    modes[-1] / modes[0],
                    (w * centre).sum(1),
                    (w * fixed).sum(1),
                    (w * (centre.astype(int) - fixed)).sum(1),
                    *extra,
                ]
            )
        )
    z = np.concatenate(rows)
    record = dict(case=case, replicates=rep, host_bootstrap=boot)
    for i, k in enumerate(
        [
            "alpha",
            "centre_au",
            "retained",
            "low",
            "mid",
            "high",
            "ratio",
            "linear",
            "fixed",
            "delta",
        ]
        + (["joined", "left"] if pool else [])
    ):
        for suffix, v in zip(["lo", "median", "hi"], np.percentile(z[:, i], [2.5, 50.0, 97.5])):
            record[k + "_" + suffix] = v
    return record


def run(folder, dest, rep):
    a, p, e, plx, fm = data(folder)
    gs = pd.read_csv(
        folder / "target_source.csv.gz", index_col="source_id", float_precision="round_trip"
    )
    a["g"] = gs.phot_g_mean_mag
    summaries(a, p, e, fm, dest)
    rows = []
    for j, key in enumerate(
        (
            "orbits",
            "bootstrap",
            "fixed_short",
            "log_prior",
            "mass_recut",
            "stellar_10pct",
            "parallax_cmd",
        )
    ):
        row = resample(key, rep, a, p, plx, fm, 261223601 + j)
        print(key, "alpha", row["alpha_median"], "mode ratio", row["ratio_median"], flush=True)
        rows.append(row)
    write(rows, "orbit_scaling", dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=DIRECT)
    cli.add_argument("--out", type=Path, default=OUTPUT)
    cli.add_argument("--rep", type=int, default=4096)
    a = cli.parse_args()
    run(a.folder, a.out, a.rep)
