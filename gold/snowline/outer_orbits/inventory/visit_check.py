"""Reweight the two possible entrants with at most one extra-noisy RV.

A flat offset is integrated separately for each instrument. This likelihood
ratio is exact for models without RV activity coefficients or binary terms.
The baseline posterior samples set the accuracy of the reweighted result.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from five_model import ADDED, INPUT, OUT, MODES, System, orbital_xy
from assess import parameters
from forecast_rv import get_draws
from orbit_checks import weights
from posterior import quant, write
from migrations import classify


def influence(s, p):
    if s.binary or s.use_short:
        raise ValueError("This calculation integrates only RV offsets")
    r = s.rv
    j = r[:, 3].astype(int)
    w = 1.0 / (r[:, 2] + p[:, 15 + j] ** 2)
    total = w @ np.eye(s.nrv)[j]
    t = r[:, 0][None, :]
    residual = r[:, 1] - orbital_xy(t, p.T[:, :, None])[2]
    if s.count > 1:
        residual -= orbital_xy(t, p.T[7:, :, None])[2]
    coef = (residual * w) @ np.eye(s.nrv)[j] / total
    return (residual - coef[:, j]) * w, w * (1.0 - w / total[:, j])


def likelihood_ratio(q, w, extra):
    a = 1.0 + extra ** 2 * w
    if not (a > 0.0).all():
        raise ValueError("Nonpositive determinant")
    return 0.5 * (q * q * extra ** 2 / a - np.log(a))


def run(lib, folder, out):
    table = []
    for hd in ADDED:
        for tag in ("joint", "nightly"):
            s = System(hd, lib, **MODES[tag])
            draws = get_draws(folder, tag, hd)
            samples = np.vstack(draws)
            _, a = parameters(hd, tag, samples)
            i, o = classify(a["mj"], a["au"])
            subset = i if hd == 169830 else o
            ls = {width: [] for width in (15.0, 75.0)}
            for first in range(0, len(samples), 512):
                q, w = influence(s, samples[first : first + 512])
                for width in ls:
                    ratios = likelihood_ratio(q, w, width)
                    # Half prior probability for no change. Divide the other
                    # half equally among measurements, integrating identity.
                    mix = np.logaddexp(0.0, logsumexp(ratios, axis=1) - np.log(len(s.rv))) - np.log(
                        2.0
                    )
                    ls[width].append(mix)
            for k in (-1, *range(len(draws))):
                ix = slice(None) if k < 0 else slice(k * len(draws[k]), (k + 1) * len(draws[k]))
                for width, parts in [(0.0, [np.zeros(len(samples))])] + list(ls.items()):
                    logs = np.concatenate(parts)[ix]
                    wt = weights(logs)
                    row = dict(
                        hd=hd,
                        mode=tag,
                        run=k,
                        extra=width,
                        n=len(wt),
                        ess=1.0 / (wt @ wt),
                        largest=wt.max(),
                        log_ratio=logsumexp(logs) - np.log(len(wt)),
                        in_bin=wt @ subset[ix],
                    )
                    for field in ("period_yr", "mj", "e", "au"):
                        row[field] = quant(a[field][ix], wt)["p50"]
                    table.append(row)
    write(table, "visit_check", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    run(**vars(p.parse_args()))
