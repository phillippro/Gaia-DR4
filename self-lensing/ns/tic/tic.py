"""Offline TIC 119830871: an AL+RV refit, per-band visit audit and lens-radius controls.
Usage: OPENBLAS_NUM_THREADS=1 python tic.py /path/to/TIC119830871_Analysis.zip
"""

import argparse
from io import BytesIO
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.special import softmax
from scipy.stats import multivariate_t

NAMES = "P tc h k ci node K gamma east north pmra pmdec pi_raw j_al j_rv".split()


def refit(a, v, s, rng):
    """New importance weights from the original AL/RV rows. Old chain only sets proposal."""
    t = np.r_[a.btjd_tdb, v.btjd_tdb]
    n = len(a)
    dt = a.dt_tcb.to_numpy() / 365.25
    z = s[NAMES].to_numpy()
    mu, cov = z.mean(0), np.cov(z.T)
    mu[-2:] = 0
    cov[-2:, :] = cov[:, -2:] = 0
    cov[-2:, -2:] = np.diag(np.mean(z[:, -2:] ** 2, 0))
    prop = multivariate_t(mu, 1.05 * cov, df=16)
    q = prop.rvs(60000, random_state=rng)

    def logp(x):
        P, tc, h, k, ci, node, K, g, dx, dy, mx, my, pi, ja, jv = x.T[:, :, None]
        e, w = np.hypot(h, k), np.arctan2(k, h)
        r = np.sqrt(1 - e * e)
        ec = np.arctan2(r * np.cos(w), e + np.sin(w))
        M = 2 * np.pi * (t - tc) / P + ec - e * np.sin(ec)
        E = M
        for _ in range(5):
            E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        X, Y = np.cos(E) - e, r * np.sin(E)
        A = np.cos(w) * X - np.sin(w) * Y
        B = np.sin(w) * X + np.cos(w) * Y
        rv = g + K * (A[:, n:] / (1 - e * np.cos(E[:, n:])) + h)
        a1 = (
            K
            * P
            * 86400
            * r
            / (2 * np.pi * 149597870.7 * np.sqrt(1 - ci * ci))
            * (pi + 0.058924)
        )
        east = (
            dx + mx * dt + a1 * (A[:, :n] * np.sin(node) + ci * B[:, :n] * np.cos(node))
        )
        north = (
            dy + my * dt + a1 * (A[:, :n] * np.cos(node) - ci * B[:, :n] * np.sin(node))
        )
        al = (
            east * a.sina.values
            + north * a.cosa.values
            + pi * a.parallax_factor_al.values
        )
        var = np.hstack(
            [a.sigma_al.values**2 + ja**2, v.radial_velocity_error.values**2 + jv**2]
        )
        d = np.hstack([al - a.centroid_pos_al.values, rv - v.radial_velocity.values])
        ll = -0.5 * (np.log(var) + 7 * np.log1p(d * d / var / 6)).sum(1)
        ll -= 0.5 * ((ja[:, 0] / 0.10) ** 2 + (jv[:, 0] / 5) ** 2)
        ok = (
            (e < 0.3)
            & (abs(ci) < 0.95)
            & (abs(P - 10.671) < 0.02)
            & (abs(tc - 932.5) < 1)
            & (K > 0)
            & (abs(node - 5.7) < np.pi)
        )
        return np.where(ok[:, 0], ll, -np.inf)

    w = softmax(
        np.concatenate([logp(b) for b in np.array_split(q, 100)]) - prop.logpdf(q)
    )
    ess = 1 / (w @ w)
    assert ess > 10000
    d = pd.DataFrame(q[rng.choice(len(q), 30000, p=w)], columns=NAMES)
    m1 = rng.normal(0.84, 0.06, len(d))
    d["R1"] = rng.normal(0.77, 0.035, len(d))
    d["u"] = rng.normal(0.60, 0.09, len(d)).clip(0.15, 0.95)
    d["D"] = rng.normal(0.73, 0.05, len(d)).clip(0.5, 1)
    e2 = d.h**2 + d.k**2
    f = 1.036149e-7 * d.P * d.K**3 * ((1 - e2) / (1 - d.ci**2)) ** 1.5
    m = np.full(len(d), 1.30)
    for _ in range(8):
        m -= (m**3 - f * (m1 + m) ** 2) / (3 * m**2 - 2 * f * (m1 + m))
    d["M2"] = m
    assert np.max(abs(m**3 / (m1 + m) ** 2 - f)) < 1e-8
    a0 = 215.032 * ((m1 + m) * (d.P / 365.25) ** 2) ** (1 / 3)
    sep = a0 * (1 - e2) / (1 + d.k)
    d["RE"] = np.sqrt(4 * 1.47663 * m * sep * np.sqrt(1 - d.ci**2) / 695700)
    d["b"] = abs(d.ci) * sep / d.R1
    d["tau"] = d.P / (2 * np.pi) * d.R1 / a0 * np.sqrt(1 - e2) / (1 + d.k)
    d["duration_h"] = 48 * d.tau * np.sqrt(np.maximum(0, 1 - d.b**2))
    return d, ess


def tess(d, wins):
    """Exposure-integrated small-lens templates in the saved GP whitening matrices."""
    linear, quad = np.zeros((2, len(d)))
    per_sector = []
    for a in wins:
        prev = linear - 0.5 * quad
        whiten = a["W"]
        y = whiten @ a["res"]
        for lo in range(0, len(d), 750):
            k = slice(lo, lo + 750)
            s = d.iloc[k]
            P, tc, tau, b, R, u, D, re = (
                s[["P", "tc", "tau", "b", "R1", "u", "D", "RE"]]
                .to_numpy()
                .T[:, :, None]
            )
            z = (a["t"] - tc - a["transit"] * P) / tau
            width = a["width"] / tau
            r = np.sqrt(np.maximum(0, 1 - b * b))

            def integral(x):
                x = np.clip(x, -r, r)
                f = x * np.sqrt(np.maximum(0, r * r - x * x)) + r * r * np.arcsin(
                    np.clip(x / np.maximum(r, 1e-15), -1, 1)
                )
                return (1 - u) * x + 0.5 * u * f

            amp = 2e6 * (re / R) ** 2 * D / (1 - u / 3)
            h = amp * (integral(z + 0.5 * width) - integral(z - 0.5 * width)) / width
            h = h @ whiten.T
            linear[k] += h @ y
            quad[k] += (h * h).sum(1)
        per_sector.append(linear - 0.5 * quad - prev)
    return linear, quad, per_sector


def probabilities(d, wins, label, rows):
    dot, norm2, per_sector = tess(d, wins)
    cross = d.b.to_numpy() < 1
    if "llphot" in d:
        np.testing.assert_allclose(dot - 0.5 * norm2, d.llphot, atol=2e-4)
    for radius in [0.0, 0.003, 0.004, 0.005]:
        scale = 1 - radius**2 / (2 * d.RE.values**2)
        ll = scale * dot - 0.5 * scale**2 * norm2
        w = softmax(ll)
        bf = np.exp(ll).mean()
        if radius == 0:
            bf0, w0 = bf, w
        rows.append(
            dict(
                run=label,
                lens_Rsun=radius,
                BF_vs_no_pulse=bf,
                BF_point_over_radius=bf0 / bf,
                cross_before=cross.mean(),
                cross_after=w @ cross,
                mass_gt1p38_after=w @ (d.M2.values > 1.38),
                TESS_update_ESS=1 / (w @ w),
            )
        )
    return w0, per_sector


def visits(d, w, times):
    dt = (times[:, None] - d.tc.values) / d.P.values
    hours = (dt - np.rint(dt)) * d.P.values * 24
    hit = abs(hours) < d.duration_h.values / 2
    return np.median(hours, 1), hit, hit.mean(1), hit @ w


def audit(g, runs, out):
    rows, nearby, checks = [], [], []
    for band in ["g", "bp", "rp"]:
        good = (
            np.isfinite(g[band + "_obs_time"])
            & np.isfinite(g[band + "_flux"])
            & (g[band + "_flux_error"] > 0)
        )
        tab = g[good]
        flux, err = (tab[band + "_" + k].astype(float) for k in ["flux", "flux_error"])
        times = (
            Time(tab[band + "_obs_time"] + 2455197.5, format="jd", scale="tcb").tdb.jd
            - 2457000
        )
        i, j = np.where(abs((times[:, None] - times) * 24 - 4.23) < 0.10)
        diff = 1e6 * (flux[i] / flux[j] - 1)
        for name, d, w in runs:
            dt, hit, p, pt = visits(d, w, times)
            event = np.argmax(p)
            (idx,) = np.flatnonzero(i == event)
            ref = j[idx]
            assert not hit[ref].any()
            controls = diff[~(hit[i].any(1) | hit[j].any(1))]
            tail = (1 + sum(controls >= diff[idx])) / (1 + len(controls))
            sigma = (
                1e6
                * flux[event]
                / flux[ref]
                * np.hypot(err[event] / flux[event], err[ref] / flux[ref])
            )
            rows.append(
                dict(
                    run=name,
                    band=band,
                    n=len(tab),
                    p_any=hit.any(0).mean(),
                    p_any_TESS=hit.any(0) @ w,
                    p_multiple=(hit.sum(0) > 1).mean(),
                    transit_id=tab["transit_id"][event],
                    reference=tab["transit_id"][ref],
                    lag_h=(times[event] - times[ref]) * 24,
                    dt_h=dt[event],
                    p_hit=p[event],
                    p_hit_TESS=pt[event],
                    delta_ppm=diff[idx],
                    formal_ppm=sigma,
                    n_controls=len(controls),
                    empirical_upper_rank=tail,
                )
            )
            for k in np.where(abs(dt) < 9)[0]:
                nearby.append(
                    dict(
                        run=name,
                        band=band,
                        transit_id=tab["transit_id"][k],
                        btjd=times[k],
                        dt_h=dt[k],
                        p_hit=p[k],
                        p_hit_TESS=pt[k],
                        acq=tab["transit_acq_flags"][k],
                        proc=tab["transit_proc_flags"][k],
                    )
                )
            if band == "g":
                z = (times[event] - d.tc.values) / d.P.values
                chord = (z - np.rint(z)) * d.P.values / d.tau.values
                mu = np.sqrt(np.maximum(0, 1 - d.b.values**2 - chord**2))
                for radius in ([0.0, 0.004] if "RE" in d else [0.0]):
                    if "RE" in d:
                        amp = 1e6 * (2 * d.RE.values**2 - radius**2) / d.R1.values**2
                    else:
                        amp = d.A0.values * (1 - d.u.values / 3)
                    pulse = (
                        amp
                        * (1 - d.u.values + d.u.values * mu)
                        / (1 - d.u.values / 3)
                        * hit[event]
                    )
                    recovered = (
                        (pulse[hit[event], None] + controls) > max(controls)
                    ).mean()
                    checks.append(
                        dict(
                            run=name,
                            lens_Rsun=radius,
                            n_hit=hit[event].sum(),
                            median_ppm_if_hit=np.median(pulse[hit[event]]),
                            threshold_ppm=max(controls),
                            n_controls=len(controls),
                            rate_if_hit=recovered,
                            exchangeable_rank_floor=1 / (1 + len(controls)),
                        )
                    )
    for key, records in [("visits", rows), ("nearby", nearby), ("g_injection", checks)]:
        pd.DataFrame(records).to_csv(
            out / (key + ".csv"), index=False, float_format="%.10g"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "archive",
        type=Path,
        help="full analysis zip or public self-lensing/data directory",
    )
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument(
        "--draws", type=Path, help="optional private refit draws for schedule.py"
    )
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    if args.archive.is_dir():
        g = fits.getdata(args.archive / "1957170078000152064.fits")
        s = pd.read_csv(args.archive / "tic119830871.csv.gz")
        assert set(g["source_id"]) == {1957170078000152064}
        assert len(s) == 30000 and abs(s.wt.sum() - 1) < 1e-7
        dst = out / "public"
        dst.mkdir(exist_ok=True)
        audit(g, [("archived", s, s.wt.to_numpy())], dst)
        return
    with zipfile.ZipFile(args.archive) as bundle:

        def read(name):
            return BytesIO(bundle.read("TIC119830871/tic/" + name))

        with fits.open(read("data/eph.fits")) as hd:
            g = hd[1].data.copy()
        assert set(g["source_id"]) == {1957170078000152064}
        a = pd.read_csv(read("data/ast_transit.csv"))
        v = pd.read_csv(read("data/rv.csv")).query("use==True")
        s = pd.read_csv(read("out/samples_robust.csv.gz"), compression="gzip")
        wins = [dict(np.load(read(f"out/pixel0_{sec}.npz"))) for sec in (16, 56, 83)]
    d, ess = refit(a, v, s, np.random.default_rng(19571730))
    rows, runs, qs, drop = [], [], [], []
    for name, cloud in [("archived", s), ("refit", d)]:
        w, per_sector = probabilities(cloud, wins, name, rows)
        gt = (
            Time(g["g_obs_time"] + 2455197.5, format="jd", scale="tcb").tdb.jd - 2457000
        )
        _, hit, p, _ = visits(cloud, w, gt)
        for sector, part in zip([16, 56, 83], per_sector):
            wo = softmax(np.sum(per_sector, axis=0) - part)
            drop.append(
                dict(
                    run=name,
                    removed_sector=sector,
                    p_cross=wo @ (cloud.b.values < 1),
                    p_any_G=wo @ hit.any(0),
                    p_nearest_G=wo @ hit[np.argmax(p)],
                )
            )
        runs.append((name, cloud, w))
        for field in ["P", "tc", "K", "M2", "b"]:
            lo, med, hi = np.percentile(cloud[field], [16, 50, 84])
            qs.append(
                dict(
                    run=name,
                    n_AL=len(a),
                    n_RV=len(v),
                    field=field,
                    p16=lo,
                    p50=med,
                    p84=hi,
                    refit_IS_ESS=ess if name == "refit" else None,
                )
            )
    pd.DataFrame(rows).to_csv(
        out / "tess_radius.csv", index=False, float_format="%.10g"
    )
    pd.DataFrame(qs).to_csv(out / "orbits.csv", index=False, float_format="%.10g")
    pd.DataFrame(drop).to_csv(
        out / "leave_one_out.csv", index=False, float_format="%.10g"
    )
    audit(g, runs, out)
    if args.draws:
        pulse = 2e6 * (d.RE / d.R1) ** 2 * d.D / (1 - d.u / 3)
        peak = pulse * (1 - d.u + d.u * np.sqrt(np.maximum(0, 1 - d.b**2))) * (d.b < 1)
        d[["P", "tc", "b", "tau"]].assign(peak=peak, wt=w).to_csv(
            args.draws, index=False
        )


if __name__ == "__main__":
    main()
