"""Audit the amplitude-significance boundary of released and refitted orbits."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import OUTPUT, observed, write, require, checked, GROUPS
from dr4_epochs import DIRECT
from native import unpack
from real_dr4 import series, corrected
from volume import VOLUME
from volume_catalogue import sample_frame, observed as census
from volume_nss import scaling
from volume_power import trials

THRESHOLDS = (5.0, 5.5, 6.0, 7.0)
TAU = 2.0 * np.pi


def columns(t, psi, pf, theta, derivatives=False):
    """Model of the kept transits and its analytic derivatives in the solver's column order."""
    p, e, phi, A, B, F, G = theta[5:]
    s, c = np.sin(psi), np.cos(psi)
    freq = TAU * t * 365.25 / p
    anomaly = (freq - phi + np.pi) % TAU - np.pi
    E = anomaly + 0.85 * e * np.sign(anomaly)
    for _ in range(20):
        delta = (E - e * np.sin(E) - anomaly) / (1.0 - e * np.cos(E))
        E -= delta
        if np.max(abs(delta)) < 2.0e-14:
            break
    require(np.max(abs(E - e * np.sin(E) - anomaly)) < 1.0e-11, "Bad eccentric anomaly")
    ce, se = np.cos(E), np.sin(E)
    yfac = np.sqrt(1.0 - e * e)
    x, y = ce - e, yfac * se
    dx, dy = A * c + B * s, F * c + G * s
    base = np.column_stack((s, c, pf, t * s, t * c))
    if not derivatives:
        return base @ theta[:5] + x * dx + y * dy
    factor = (yfac * ce * dy - se * dx) / (1.0 - e * ce)
    return np.column_stack(
        (
            base,
            -factor * freq / p,
            factor * se - dx - e * se * dy / yfac,
            -factor,
            c * x,
            s * x,
            c * y,
            s * y,
        )
    )


def formal_error(jac, theta, err, chi):
    """Independent QR error propagation for a non-template orbit with CCD-level inflation."""
    n = len(err)
    r = np.linalg.qr(jac / err[:, None], mode="r")
    dof = 8 * n - 12
    inflate = np.sqrt((7.0 * n + chi) / dof / (1.0 - 2.0 / (9.0 * dof)) ** 3)
    # The gradient of the largest singular value is the outer product of its two singular vectors.
    a = theta[8:].reshape(2, 2)
    u, s, v = np.linalg.svd(a)
    g = np.zeros(12)
    g[8:] = np.outer(u[:, 0], v[0]).ravel()
    sig = inflate * np.linalg.norm(np.linalg.solve(r.T, g))
    sigp = inflate * np.linalg.norm(np.linalg.solve(r.T, np.eye(12)[:, 5]))
    return s[0] / sig, sigp


def scan_precision(folder, cat, dest, native_steps=False):
    table, trace, extra = [], [], []
    for tag in ("target", "edge", "wide", "surveyextra"):
        root = folder if tag == "surveyextra" else DIRECT
        t = pd.read_parquet(root / (tag + "_real.parquet")).set_index("source_id")
        epochs = pd.read_parquet(root / (tag + "_epochs.parquet")).groupby("source_id")
        ref = cat.loc[t.index]
        sources = None
        if native_steps:
            sources = pd.read_csv(
                root / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
            )
        for sid, r in t.iterrows():
            th, cov = unpack(r.solution)
            pub = ref.loc[sid]
            a = th[8:].reshape(2, 2)
            u, s, v = np.linalg.svd(a)
            g = np.outer(u[:, 0], v[0]).ravel()
            reconstructed = s[0] / np.sqrt(g @ cov[8:, 8:] @ g)
            value = (
                r.a0_mas / r.sigma_a0_mas
                if "sigma_a0_mas" in r and np.isfinite(r.sigma_a0_mas)
                else reconstructed
            )
            record = dict(
                source_id=sid,
                sample=tag,
                admitted=r.admitted,
                bits=r.bits,
                match=(r.bits == pub.flag_bits),
                template=bool(r.template),
                period=r.period_days,
                published_period=pub.period_days,
                local_mass_function=r.mass_function_msun,
                ref_mass_function=pub.mass_function_msun,
                published_snr=pub.a0_mas / pub.sigma_a0_mas,
                local_snr=value,
                local_covariance_snr=reconstructed,
                ref_error_days=pub.sigma_period_days,
                fitted_error_days=np.sqrt(cov[5, 5]),
                profile_ess=pub.lp_ess,
            )
            if not r.template:
                keep = np.unpackbits(np.frombuffer(r.keep, dtype=np.uint8), count=r.n).astype(bool)
                t0, psi, pf, _, err, _ = [x[keep] for x in series(epochs.get_group(sid))]
                err = err * r.k
                coords = t0, psi, pf
                jac = columns(*coords, th, True)
                analytic, period_err = formal_error(jac, th, err, r.chi2_orbit)
                record.update(analytic_snr=analytic, analytic_error_days=period_err)
                if not record["match"] or abs(value / analytic - 1.0) > 0.01 or analytic <= 5.0:
                    if native_steps:
                        series0 = series(epochs.get_group(sid))
                        y = corrected(sources.loc[sid], series0, r.perspective_corrected)[keep]
                    for scale in [1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3]:
                        diff = np.array(
                            [
                                (columns(*coords, th + j) - columns(*coords, th - j))
                                / (2.0 * scale)
                                for j in np.eye(12) * scale
                            ]
                        ).T
                        sn, sp = formal_error(diff, th, err, r.chi2_orbit)
                        if native_steps:
                            import gaiamock as gm
                            from gaiamock.dr4.catalog import c_funcs

                            def resid(b):
                                return gm.get_astrometric_residuals_12par(
                                    *coords, y, err, b, c_funcs(), reject_outlier=False
                                )

                            full = np.array(
                                [
                                    (resid(th + j) - resid(th - j)) / (2.0 * scale)
                                    for j in np.eye(12) * scale
                                ]
                            ).T
                            sn2, sp2 = formal_error(full, th, np.ones_like(err), r.chi2_orbit)
                            extra.append(
                                dict(source_id=sid, step=scale, native_snr=sn2, native_p_err=sp2)
                            )
                        trace.append(
                            dict(
                                source_id=sid,
                                match=record["match"],
                                step=scale,
                                significance=sn,
                                period_error=sp,
                                entered=sn > 5.0,
                                analytic=analytic,
                                analytic_p_err=period_err,
                                local=value,
                                published=record["published_snr"],
                            )
                        )
            table.append(record)
    z = pd.DataFrame(table)
    require(z.source_id.is_unique and len(z) == 1168, "Missing refits in uncertainty audit")
    np.testing.assert_allclose(z.period, z.published_period, rtol=1.0e-6)
    np.testing.assert_allclose(z.local_mass_function, z.ref_mass_function, rtol=1.0e-5)
    write(z, "precision_audit", dest)
    if native_steps:
        pd.DataFrame(extra).to_csv(folder / "threshold_native.tsv", index=False, sep="\t")
    if trace:
        saved = pd.read_csv(folder / "threshold_native.tsv", sep="\t", float_precision="round_trip")
        steps = pd.DataFrame(trace).merge(saved, on=["source_id", "step"], validate="one_to_one")
        require(len(steps) == len(trace) == len(saved), "Missing native sensitivity data")
        write(steps, "precision_derivatives", dest)
        write(steps.loc[~steps.match], "precision_steps", dest)
    summaries = []
    for name, v in [("all", z)] + list(z.groupby("sample")):
        p = v.loc[~v.template]
        delta = abs(p.local_snr / p.published_snr - 1.0)
        err = abs(p.local_snr / p.analytic_snr - 1.0)
        summaries.append(
            dict(
                sample=name,
                total=len(v),
                agreement=v.match.sum(),
                ordinary=len(p),
                median_change=delta.median(),
                p95_change=delta.quantile(0.95),
                max_change=delta.max(),
                median_derivative_change=err.median(),
                p95_derivative_change=err.quantile(0.95),
                max_derivative_change=err.max(),
                beyond_1pct=(err > 0.01).sum(),
                below5_analytic=p.analytic_snr.le(5.0).sum(),
            )
        )
    write(summaries, "precision_summary", dest)
    print(pd.DataFrame(summaries).to_string(index=False), flush=True)
    if trace:
        print(
            steps[steps.source_id.eq(1898472649751867264) | ~steps.match].to_string(index=False),
            flush=True,
        )


def run(folder, dest, rep, measured, native_steps=False):
    a, _, cat = sample_frame(folder)
    scan_precision(folder, cat, dest, native_steps)
    measured_rows, exposures = [], []
    for i, (case, d) in enumerate((("target", observed()), ("survey", census(a)))):
        v = cat.loc[d.source_id]
        ratio = (v.a0_mas / v.sigma_a0_mas).to_numpy()
        for j, k in enumerate(THRESHOLDS):
            z = d[ratio > k].reset_index(drop=True)
            r = scaling(z, case, np.random.default_rng([202612241, i, j]), rep)
            r.update(threshold=k, excluded=len(d) - len(z))
            measured_rows.append(r)
        if measured:
            continue
        if case == "target":
            x = checked("target")
            x = x[x.injected].copy()
        else:
            x = trials(folder)
        x["sn"] = x.a0_mas / x.sigma_a0_mas
        for (noise, g), s in x[x.true_mj.ge(5) & x.true_mj.lt(20)].groupby(["noise", "group"]):
            for name in ("all", "centre", "outer"):
                c = s if name == "all" else s[s.true_band.eq(name)]
                for level in THRESHOLDS:
                    sel = c.selected & c.sn.gt(level)
                    keep = sel & c.err.le(0.05)
                    w = c.area.to_numpy()
                    exposures.append(
                        dict(
                            case=case,
                            noise=noise,
                            group=g,
                            band=name,
                            threshold=level,
                            n=len(c),
                            selected=sel.sum(),
                            accurate=keep.sum(),
                            p_selected=np.average(sel, weights=w),
                            p_accurate=np.average(keep, weights=w),
                        )
                    )
    write(measured_rows, "precision_scaling", dest)
    if not measured:
        write(exposures, "precision_response", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    p.add_argument("--measured", action="store_true")
    p.add_argument("--native-steps", action="store_true")
    a = p.parse_args()
    run(a.folder, a.out, a.rep, a.measured, a.native_steps)
