"""Directly integrate both noisy-visit models for HD 183263.

Proposals learn from a pilot targeting a 50:50 mixture of the two models.
Each importance integral then uses its own target and the actual proposal
density. No individual point is discarded. The two observing cadences
are sensitivity checks with overlapping data.
"""
import argparse
import ctypes
from pathlib import Path
import time
import numpy as np
from scipy.special import logsumexp
from scipy.stats import genpareto

from five_model import INPUT, OUT, HOST, MODES, System, derive
from integrate import proposal
from importance import mixture_draw
from mass_scale import cuts, membership
from pilots import kernel
from posterior import write, quant
from visit_check import influence, likelihood_ratio

HD = 183263
WIDTHS = (15.0, 75.0)


class VisitModel(System):
    def __init__(self, lib, tag):
        if tag not in ("joint", "nightly"):
            raise ValueError(tag)
        super().__init__(HD, lib, **MODES[tag])
        if self.count != 2 or self.use_short or self.binary or self.nrv > 5:
            raise ValueError("Need two Keplerians and instrument offsets only")
        f = ctypes.CDLL(str(Path(lib).resolve())).two_visit_ratios
        i = ctypes.c_int
        d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
        f.argtypes = [i, d, i, d, d, d]
        f.restype = None
        self.visit_fn = f

    def ratios(self, p, fit):
        if fit.shape != (len(p), 17) or p.shape != (len(p), 20):
            raise ValueError("Expected full fit at each decoded orbit")
        ans = np.zeros((len(p), 2))
        self.visit_fn(len(p), np.ascontiguousarray(p, dtype="d"), len(self.rv), self.rv, fit, ans)
        return ans

    def density(self, x):
        p, v = self.decode(x)
        ok = np.isfinite(v)
        if ok.any():
            fit = self.evaluate(p[ok])
            ratios = self.ratios(p[ok], fit)
            v[ok] += fit[:, :2].sum(1) + np.logaddexp(*ratios.T) - np.log(2.0)
        return v


def conditional(s, p, ratio, weights):
    """Posterior probability of no change and of changing each individual visit."""
    n = len(s.rv)
    pr = np.zeros((2, n + 1))
    for j in range(0, len(p), 512):
        ix = slice(j, j + 512)
        q, w = influence(s, p[ix])
        for k, sig in enumerate(WIDTHS):
            log = likelihood_ratio(q, w, sig) - np.log(2.0 * n)
            z = np.logaddexp(-np.log(2.0), logsumexp(log, axis=1))
            np.testing.assert_allclose(z, ratio[ix, k], rtol=1.0e-8, atol=1.0e-8)
            pr[k, 0] += weights[ix, k] @ (0.5 * np.exp(-z))
            pr[k, 1:] += weights[ix, k] @ np.exp(log - z[:, None])
    np.testing.assert_allclose(pr.sum(1), np.ones(2), atol=2.0e-9, rtol=0.0)
    return pr


def fit(tag, s, pilot, run, n=131072):
    seed = [2026122459, HD, list(MODES).index(tag), run]
    with np.load(pilot / f"{tag}_{HD}_{run}.npz") as a:
        start = a["start"]
    chain, rates = kernel(s, start, [*seed, 0], 56, 1200, 2304, 8)
    k = 12 if run == 0 else 16
    mid, mix = proposal(s, chain, [*seed, 1], k)
    rng = np.random.default_rng([*seed, 2])
    x, lq = mixture_draw(mix, n, rng)
    p, v = s.decode(x)
    ok = (abs(x[:, s.angles] - mid[s.angles]) < np.pi).all(1) & np.isfinite(v)
    p = p[ok]
    base = s.evaluate(p)
    ratio = s.ratios(p, base)
    logs = (v[ok] + base[:, :2].sum(1) - lq[ok])[:, None] + ratio
    norm = logsumexp(logs, axis=0)
    weights = np.exp(logs - norm)
    impact = conditional(s, p, ratio, weights)
    host = rng.normal(*HOST[HD], len(p))
    vals = derive(p, host)
    vals["e"] = p[:, 1]
    c = cuts(p)
    mu, sigma = HOST[HD]
    in_bin = membership(c, mu, sigma, False)[1]
    down = membership(c, 0.9 * mu, sigma, False)[1]
    for i, width in enumerate(WIDTHS):
        w = weights[:, i]
        a = np.sort(w)
        m = int(min(0.2 * len(w), 3.0 * np.sqrt(len(w))))
        shape = genpareto.fit(a[-m:] / a[-m - 1] - 1.0, floc=0.0)[0]
        b = impact[i]
        j = int(np.argmax(b[1:]))
        point = s.rvdata.iloc[j]
        row = dict(
            hd=HD,
            mode=tag,
            run=run,
            extra=width,
            n=n,
            valid=len(p),
            components=k,
            burn_accept=rates[0],
            accept=rates[1],
            ess=1.0 / (w @ w),
            largest=w.max(),
            shape=shape,
            log_int=norm[i] - np.log(n),
            no_change=b[0],
            tel=point.tel,
            jd=point.jd,
            rv=point.rv,
            sigma=point.sigma,
            visit_prob=b[j + 1],
            in_bin=w @ in_bin,
            lower_scale=w @ down,
        )
        for field in ("period_yr", "mj", "e", "au"):
            row.update({field + "_" + key: value for key, value in quant(vals[field], w).items()})
        yield row


def compute(lib, pilot, out):
    rows = []
    start = time.monotonic()
    for tag in ("joint", "nightly"):
        s = VisitModel(lib, tag)
        for run in (0, 1):
            for row in fit(tag, s, pilot, run):
                print(
                    tag,
                    run,
                    row["extra"],
                    np.round(
                        [
                            row[j]
                            for j in (
                                "ess",
                                "largest",
                                "shape",
                                "log_int",
                                "visit_prob",
                                "in_bin",
                                "lower_scale",
                                "mj_p50",
                                "e_p50",
                            )
                        ],
                        5,
                    ),
                    "elapsed",
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
                rows.append(row)
    write(rows, "visit_refit", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--pilot", type=Path, default=INPUT / "chains")
    compute(**vars(p.parse_args()))
