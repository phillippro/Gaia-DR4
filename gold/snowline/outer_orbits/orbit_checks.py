"""Combine independent integrals. Evaluate sensitivity, data fit and prediction from the draws."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from kepler_fit import INPUT, OUT, Target, HD, PHYSICAL, MJ, LINEAR, axis, DAYS
from posterior import derive, write, quant, membership, MASSES
from forecast_rv import get_draws
from sample import MODES


NOMINAL = ("joint", "early", "updated")
CASES = NOMINAL + ("broad_visit", "broad_nightly", "updated_no_activity", "updated_gaia")
FIELDS = ("period_yr", "e", "mj", "au", "inclination", "edge_on_mj")
ALT = ("small_frame", "wide_orbit", "bare_field")


def included(tag, hd):
    if tag.startswith("broad_"):
        return hd == 26161
    if tag.endswith("_no_activity"):
        return hd == 68988
    return True


def weights(a):
    return np.exp(a - logsumexp(a))


def sensitivity(p, a, w, law, header):
    if not np.isfinite(w).all() or abs(w.sum() - 1.0) > 1.0e-10:
        raise ArithmeticError("Weights")
    row = dict(
        **header,
        variant=law,
        **membership(a, w),
        ess_fraction=1.0 / (len(p) * (w @ w)),
        largest=w.max(),
        sd_e=np.sqrt(w @ (p[:, 1] - w @ p[:, 1]) ** 2)
    )
    for key in FIELDS:
        for name, value in quant(a[key], w).items():
            row[key + "_" + name] = value
    return row


def tilted(p, host, values):
    m = values["mj"] / MJ
    return dict(
        log_mass=1.0 / (1.0 - (2.0 / 3.0) * m / (host + m)),
        thermal=2.0 * p[:, 1],
        declining_e=2.0 * (1.0 - p[:, 1]),
        longer=np.sqrt(p[:, 0]),
        shorter=1.0 / np.sqrt(p[:, 0]),
    )


def check_residuals(t, head, p, fit):
    # Evaluate one real orbit rather than a vector of marginal medians.
    k = fit[:, :2].sum(1).argmax()
    q = p[k]
    ref, d = t.independent(q)
    np.testing.assert_allclose(fit[k], ref, rtol=5.0e-6, atol=3.0e-5)
    r, v, _ = d[0]
    a, er, _ = d[1]
    ng = len(t.sky)
    h2 = np.sum(a[ng:] ** 2)
    u = abs(r).argmax()
    b = abs(a[:ng]).argmax()
    z = dict(
        **head,
        rv_days=np.ptp(t.rv[:, 0]),
        covered=np.ptp(t.rv[:, 0]) / q[0],
        rv_rms=np.std(r * v),
        rv_peak=abs(r[u]),
        rv_jd=t.rv[u, 0],
        al_rms=np.std(a[:ng] * er[:ng]),
        al_peak=abs(a[b]),
        peak_transit=int(t.gaia.transit_id.iloc[b]),
        q_reference=h2,
        hip_in_fit=bool(len(t.hip))
    )
    z.update({key: value for key, value in zip(LINEAR, fit[k])})
    z.update({key: value for key, value in zip(PHYSICAL[: t.n], q)})
    return z


def combine(folder, lib, out):
    summaries, variants, checks, repeat = [], [], [], []
    for tag in CASES:
        for hd in HD:
            if not included(tag, hd):
                continue
            t = Target(hd, lib, **MODES[tag])
            draws = get_draws(folder, tag, hd)
            if len(draws) != (3 if tag in ("updated", "joint") else 2):
                raise ValueError("Check independent integrals")
            p = np.vstack(draws)
            assert p.shape == (8192 * len(draws), 16)
            head = dict(
                hd=hd,
                mode=tag,
                n=len(p),
                rv_visits=len(t.rv),
                transits=len(t.sky),
                historical=len(t.hip),
            )
            rng = np.random.default_rng([2026122416, hd, list(MODES).index(tag)])
            z = rng.standard_normal(len(p))
            host = t.h.mass_c + t.h.mass_err_c * z
            core = {key: p[:, k] for k, key in enumerate(PHYSICAL[: t.n])}
            v = derive(p, host)
            a = {**core, **v}
            for key, data in a.items():
                summaries.append(dict(**head, quantity=key, **quant(data), sd=np.std(data)))
            w = np.ones(len(p)) / len(p)
            variants.append(sensitivity(p, a, w, "reference", head))
            # In the broad-visit case the conditional linear coefficients
            # belong to the nominal Gaussian component. Skip residual summaries.
            if t.extra is None:
                fit = t.evaluate(p)
                checks.append(check_residuals(t, head, p, fit))
            if tag not in NOMINAL:
                continue
            # Repeat prior and host alternatives on the independent draws.
            for key, u in tilted(p, host, a).items():
                variants.append(sensitivity(p, a, u / u.sum(), key, head))
            if hd in MASSES:
                m, s = MASSES[hd]
                h = m + s * z
                alt = {**core, **derive(p, h)}
                u = tilted(p, h, alt)["log_mass"]
                variants.append(sensitivity(p, alt, u / u.sum(), "An_primary", head))
            if tag != "updated":
                continue
            for key in ALT:
                other = Target(hd, lib, **MODES[key])
                ll = other.evaluate(p)[:, 1] - fit[:, 1]
                w = weights(ll)
                variants.append(sensitivity(p, a, w, key, head))
                for run in range(len(draws)):
                    ok = slice(run * 8192, (run + 1) * 8192)
                    b = {k: v[ok] for k, v in a.items()}
                    row = sensitivity(
                        p[ok],
                        b,
                        weights(ll[ok]),
                        key,
                        dict(hd=hd, run=run, n=8192, log_ratio=logsumexp(ll[ok]) - np.log(8192.0)),
                    )
                    repeat.append(row)
    write(summaries, "independent", out)
    write(variants, "sensitivity", out)
    write(checks, "fit", out)
    write(repeat, "sensitivity_repeat", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    combine(**vars(p.parse_args()))
