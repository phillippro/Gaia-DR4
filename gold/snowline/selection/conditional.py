"""Condition on both the observed period histogram and host counts.

Within each sensitivity half, every survey has the same two margins of a
3 x K table. A multiplicative distortion common to all host masses in each
fitted period bin, or common to all periods within a host bin, cancels.
No Markov chain or asymptotic chi-squared threshold is used.
"""
import argparse
import ctypes
from pathlib import Path
import time

import numpy as np
from scipy.special import xlogy

from audit import OUTPUT, require, write
from model import NBIN, Response, observed_counts, selected, NULL_LAWS, SIGNALS, STRESS, NAMES
from power import EXPERIMENTS, PRIMARY, Search, divide, KEYS, limits, quantile95, relabel

TAGS = (PRIMARY, "target_sky_a", "target_sky_b", "target_knee", "target_residual")


def tilt(p, rows, cols):
    """Improve DP conditioning by row and column scaling, preserving all odds ratios."""
    q = np.array(p, copy=True, dtype=float)
    if q.ndim == 2:
        q = q[None, :]
    require(
        q.shape[1] == 3 and np.min(q) > 0 and np.all(rows > 0) and rows.sum() == cols.sum(),
        "Positive model and consistent margins required",
    )
    q /= q.sum(axis=1, keepdims=True)
    for iteration in range(300):
        current = (q * cols).sum(axis=-1)
        if np.max(abs(current - rows)) < 2.0e-9:
            return q
        q *= (rows / current)[:, :, None]
        q /= q.sum(axis=1, keepdims=True)
    raise ArithmeticError("Conditional row scaling did not converge")


def forward(q, rows, cols):
    """Joint PMF of counts in rows 1 and 2, truncated above the requested totals."""
    middle, high = map(int, rows[1:])
    order = np.repeat(np.arange(len(cols)), cols)
    f = np.zeros((len(order) + 1, middle + 1, high + 1))
    f[0, 0, 0] = 1.0
    for j, k in enumerate(order):
        f[j + 1] = q[0, k] * f[j]
        f[j + 1, 1:, :] += q[1, k] * f[j, :-1, :]
        f[j + 1, :, 1:] += q[2, k] * f[j, :, :-1]
    return f, order


def coeffs(p, rows, cols, lib=None):
    p = np.ascontiguousarray(p, dtype=np.float64)
    c = np.ascontiguousarray(cols, dtype=np.int32)
    require(
        p.ndim == 3
        and p.shape[1:] == (3, len(c))
        and (c >= 0).all()
        and rows.shape == (3,)
        and (rows >= 0).all()
        and rows.sum() == c.sum(),
        "Bad DP dimensions",
    )
    if lib is None:
        return np.array([forward(q, rows, c)[0][-1, -1, -1] for q in p])
    get = lib.margin_prob
    fptr = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
    iptr = np.ctypeslib.ndpointer(dtype=np.int32, flags=("C_CONTIGUOUS", "ALIGNED"))
    get.argtypes = [ctypes.c_int, ctypes.c_int, fptr, iptr, ctypes.c_int, ctypes.c_int, fptr]
    get.restype = ctypes.c_int
    out = np.empty(len(p))
    if get(len(p), len(c), p, c, int(rows[1]), int(rows[2]), out):
        raise MemoryError("Could not allocate row probability matrix")
    require(np.isfinite(out).all() and np.min(out) > 0, "Invalid conditional normalizer")
    return out


def backwards(q, rows, cols, rng, rep):
    """Exact independent draws from the conditional table distribution."""
    f, order = forward(q, rows, cols)
    i = np.full(rep, rows[1], dtype=int)
    j = np.full(rep, rows[2], dtype=int)
    sim = np.zeros((rep, 3, len(cols)), dtype=np.int32)
    for t in range(len(order) - 1, -1, -1):
        k = order[t]
        x = q[0, k] * f[t, i, j]
        y = q[1, k] * np.where(i > 0, f[t, i - 1, j], 0.0)
        z = q[2, k] * np.where(j > 0, f[t, i, j - 1], 0.0)
        u = (x + y + z) * rng.random(rep)
        # Intervals ordered so a nearly-zero trailing category cannot win
        # because of floating-point error in the normalizer.
        second = (u < y) & (y > 0)
        third = (~second) & (u < y + z) & (z > 0)
        first = ~(second | third)
        require(not np.any(first & (x <= 0)), "Conditioned on an impossible transition")
        sim[:, 0, k] += first
        sim[:, 1, k] += second
        sim[:, 2, k] += third
        i -= second
        j -= third
    require(np.all(sim.sum(axis=1) == cols) and np.all(sim.sum(axis=2) == rows), "Changed margins")
    return sim


def smoothed(response, law):
    p = response.prob(law)
    eff = response.effective(law)[:, None]
    return (p * eff + 0.5) / (eff + NBIN * 0.5)


class FixedMargins(Search):
    def __init__(self, tr, y, lib, *, background=None, fraction=None):
        super().__init__(tr)
        if background is not None:
            # The mixture is among detections in each row, before conditioning
            # on fitted-period totals. A period-only weighting then cancels.
            b = np.asarray(background, dtype=float)
            u = np.asarray(fraction, dtype=float)
            require(
                b.shape == (self.n, NBIN)
                and u.shape == (self.n,)
                and (b > 0).all()
                and np.allclose(b.sum(1), 1.0)
                and (u >= 0).all()
                and (u <= 1).all(),
                "Invalid selected mixture",
            )
            mix = (1 - u[:, None]) * self.p.reshape(-1, self.n, NBIN) + u[:, None] * b
            self.p = mix.reshape(self.p.shape)
        elif fraction is not None:
            raise ValueError("An explicit mixture requires a background response")
        self.y = y
        self.parts = []
        self.offset = np.zeros(len(self.p))
        self.q = self.p.reshape(len(self.p), self.n, NBIN).copy()
        for sl in (slice(0, None, 2), slice(1, None, 2)):
            rows = y[sl].sum(1)
            cols = y[sl].sum(0)
            q = tilt(self.q[:, sl], rows, cols)
            z = coeffs(q, rows, cols, lib)
            self.q[:, sl] = q
            self.offset -= np.log(z)
            self.parts.append((sl, rows, cols))
        # log Pr(Y | fixed margins) = sum(Y log q) + offset + constant(Y).
        # All valid surveys contain exactly y.sum() objects.
        self.logp = np.log(self.q.reshape(len(self.p), -1)) + self.offset[:, None] / y.sum()

    def score(self, y):
        y = np.atleast_2d(y)
        z = super().score(y)
        b = y.reshape(len(y), self.n, NBIN)
        dev = np.zeros(len(y))
        for sl, rows, cols in self.parts:
            a = b[:, sl]
            require(
                np.all(a.sum(axis=2) == rows) and np.all(a.sum(axis=1) == cols), "Bad survey counts"
            )
            mu = self.q[z["best"], sl] * cols
            # Residual lack of fit, with the fitted margins. Its sampling
            # distribution is simulated using the identical fitting rule.
            dev += 2 * (xlogy(a, a) - xlogy(a, mu)).sum(axis=(1, 2))
        z["deviance"] = dev
        return z

    def sample(self, p, rep, seed):
        rng = np.random.default_rng(seed)
        y = np.zeros((rep, self.n, NBIN), dtype=np.int32)
        for sl, rows, cols in self.parts:
            q = tilt(p[sl], rows, cols)[0]
            y[:, sl] = backwards(q, rows, cols, rng, rep)
        return y.reshape(rep, -1)


def independence(y, rep=20000):
    """A margin-only association check on detections, with no orbit simulator."""
    rng = np.random.default_rng(261223411)
    stat = np.zeros(rep + 1)
    for sl in (slice(0, None, 2), slice(1, None, 2)):
        d = y[sl]
        r, c = d.sum(1), d.sum(0)
        mu = r[:, None] * c[None, :] / c.sum()
        p = np.broadcast_to(r[:, None] / c.sum(), d.shape)
        sim = backwards(p, r, c, rng, rep)
        table = np.concatenate([d[None, :, :], sim])
        stat += 2 * (xlogy(table, table) - xlogy(table, mu)).sum(axis=(1, 2))
    count = int((stat[1:] >= stat[0] - 1.0e-10).sum())
    return dict(
        deviance=stat[0],
        replicates=rep,
        exceed=count,
        tail=(1 + count) / (1 + rep),
        ref_median=np.median(stat[1:]),
        ref_p95=np.quantile(stat[1:], 0.95),
    )


def prepare(d, y, lib, scheme, prior, index):
    """Use a single training likelihood for the search and the nested model checks."""
    tr, ca, te = [Response(f, len(y), prior=prior) for f in divide(d, scheme)]
    return FixedMargins(tr, y, lib), ca, te, prior, index


def target_design(tag, d, y, lib):
    _, _, _, _, scheme, prior = EXPERIMENTS[tag]
    return prepare(d, y, lib, scheme, prior, TAGS.index(tag))


def experiment(tag, d, y, rep, lib, prepared=None):
    search, ca, te, prior, idx = prepared or target_design(tag, d, y, lib)
    seed = 131222 + idx
    cuts = {k: 0.0 for k in KEYS}
    thresholds = []
    for i, x in enumerate(NULL_LAWS):
        law = relabel(x, prior)
        sim = search.sample(smoothed(ca, law), rep, [seed, 1, i])
        s = search.score(sim)
        for k in KEYS:
            if k == "feature" and law.family != "smooth":
                continue
            v = float(quantile95(s[k]))
            cuts[k] = max(v, cuts[k])
            thresholds.append(dict(experiment=tag, test=k, truth=law.name, p95=v, replicates=rep))
    for row in thresholds:
        row["critical"] = cuts[row["test"]]
    obs, best, models = search.observed(y)
    for row in models:
        row.update(experiment=tag)
    dev = obs["deviance"][0]
    b = obs["best"][0]
    diag = []
    for j, (key, p) in enumerate(
        [
            ("internal", search.p[b].reshape(len(y), NBIN)),
            ("validation", smoothed(te, relabel(best, prior))),
        ]
    ):
        sim = search.sample(p, rep, [seed, 3, j])
        ref = search.score(sim)["deviance"]
        row = dict(
            experiment=tag,
            sample=key,
            best=best.family,
            centre=best.centre,
            width=best.width,
            strength=best.strength,
            trend=best.trend,
            deviance=dev,
            mc_median=np.median(ref),
            mc_p95=np.quantile(ref, 0.95),
            exceed=int((ref >= dev).sum()),
            replicates=rep,
            tail=(1 + (ref >= dev).sum()) / (rep + 1),
        )
        for k in KEYS:
            row[k] = obs[k][0]
            row[k + "_cut"] = cuts[k]
        diag.append(row)
    results = []
    for i, x in enumerate(NULL_LAWS + SIGNALS + (STRESS if tag == PRIMARY else ())):
        law = relabel(x, prior)
        sim = search.sample(smoothed(te, law), rep, [seed, 2, i])
        s = search.score(sim)
        z = dict(
            experiment=tag,
            truth=x.name,
            true_family=x.family,
            prior=law.prior,
            n=int(y.sum()),
            replicates=rep,
            min_stratum_ess=te.effective(law).min(),
            linear_beats_both=np.mean(s["linear"] > 1e-10),
            median_linear_advantage=np.median(s["lin_minus_period"]),
        )
        for k in KEYS:
            rate = np.mean(s[k] > cuts[k])
            lo, hi = limits(rate, rep)
            z[k + "_rate"] = rate
            z[k + "_lo"] = lo
            z[k + "_hi"] = hi
        for j, name in enumerate(NAMES):
            z["wins_" + name] = np.mean(s["family"] == j)
        results.append(z)
    print(tag, "best", best, "observed deviance", round(dev, 2), "cuts", cuts, flush=True)
    return dict(
        conditional_power=results,
        conditional_adequacy=diag,
        conditional_fits=models,
        conditional_critical=thresholds,
    )


def run(tags, rep, dest, lib):
    t = time.time()
    y = observed_counts(True)
    write([independence(y)], "independence", dest)
    tables = {}
    for tag in tags:
        profile, noise, cut, split, _, _ = EXPERIMENTS[tag]
        d = selected(profile, noise, cut, split)
        result = experiment(tag, d, y, rep, lib)
        for name, tab in result.items():
            tables.setdefault(name, []).extend(tab)
        print("Elapsed seconds", round(time.time() - t, 2), flush=True)
    for name, tab in tables.items():
        write(tab, name, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--experiments", nargs="+", choices=TAGS, default=TAGS)
    p.add_argument("--rep", type=int, default=4096)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument(
        "--lib",
        type=Path,
        help="Optional compiled DP library from margin.c. NumPy fallback is slower.",
    )
    args = p.parse_args()
    run(
        args.experiments,
        args.rep,
        args.out,
        ctypes.CDLL(str(args.lib.resolve())) if args.lib else None,
    )
