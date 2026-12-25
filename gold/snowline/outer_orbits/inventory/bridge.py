"""Sequential Monte Carlo check of the long and curved HD 72659 posterior.

Interpolate in log density from a fitted Student mixture to the unmodified
orbit likelihood and prior. Every move uses the exact intermediate density.
The direct importance results, including extreme weights, remain available.
"""
import argparse
from pathlib import Path
import time
import numpy as np
import pandas as pd
from scipy.special import logsumexp, gammaln

from five_model import System, MODES, HOST, INPUT, OUT, derive, TAU
from integrate import proposal
from importance import systematic, mixture_draw
from pilots import choose_blocks
from search import center_on, scale
from posterior import read, write, quant

HD = 72659


class Reference:
    def __init__(self, mix):
        self.p, self.m, self.L = mix
        self.d = self.m.shape[1]
        self.inv = np.linalg.inv(self.L).transpose(0, 2, 1).copy()
        self.df = 12.0
        v, d = self.df, self.d
        constant = gammaln((v + d) / 2) - gammaln(v / 2) - 0.5 * d * np.log(v * np.pi)
        self.level = constant + np.log(self.p) - np.log(self.L.diagonal(axis1=1, axis2=2)).sum(1)

    def draw(self, rng, n):
        z = rng.choice(len(self.p), size=n, p=self.p)
        y = rng.standard_normal((n, self.d)) * np.sqrt(
            self.df / rng.chisquare(self.df, size=(n, 1))
        )
        for i in np.unique(z):
            k = z == i
            y[k] = self.m[i] + y[k] @ self.L[i].T
        return y

    def log(self, x):
        ans = np.full(len(x), -np.inf)
        for a, m, inv in zip(self.level, self.m, self.inv):
            u = (x - m) @ inv
            r = np.einsum("ij,ij->i", u, u)
            ans = np.logaddexp(ans, a - 0.5 * (self.d + self.df) * np.log1p(r / self.df))
        return ans


def temperature(beta, ratio, goal=0.73, maximum=0.003):
    """Limit the incremental weight variance, including a check on its largest atom."""
    if not np.isfinite(ratio).all():
        raise ValueError("Nonfinite bridge")
    maximum = max(maximum, 4.0 / len(ratio))

    def stats(value):
        log = (value - beta) * ratio
        z = logsumexp(log)
        w = np.exp(log - z)
        ess = 1.0 / (w @ w)
        return w, z - np.log(len(w)), ess

    lo, hi = beta, 1.0
    for i in range(30):
        value = 1.0 if not i else (lo + hi) * 0.5
        w, inc, ess = stats(value)
        if ess >= goal * len(ratio) and w.max() <= maximum:
            lo = value
            if value == 1.0:
                break
        else:
            hi = value
    if lo <= beta:
        raise ArithmeticError("No progress on annealing path")
    return (lo, *stats(lo))


def shuffle(w, rng):
    order = rng.permutation(len(w))
    return rng.permutation(order[systematic(w[order] / w.sum(), len(w), rng)])


def density(s, x, mid):
    ok = (abs(x[:, s.angles] - mid[s.angles]) < np.pi).all(1)
    values = np.full(len(x), -np.inf)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        values[ok] = s.density(x[ok])
    if np.isnan(values).any() or np.isposinf(values).any():
        raise ArithmeticError("Bad density")
    return values


def transition(s, mid, ref, x, lp, lq, beta, sweeps, rng):
    """Metropolis moves, updating one half given the other.

    Global draws have the proposal ratio q(old)/q(new). Differential jumps
    use a symmetric distribution on the angle torus, conditional on the
    untouched half. The proposals include full-support Gaussian noise.
    """
    n, d = x.shape
    if n % 2 or sweeps < 1:
        raise ValueError("Need an even particle count and positive sweep count")
    k = n // 2
    total = np.zeros(3, int)
    accepts = np.zeros(3, int)
    eps = 0.00045 * scale(s)
    for it in range(sweeps):
        ids = rng.permutation(n)
        for half in range(2):
            a = ids[half::2]
            other = ids[1 - half :: 2]
            i = rng.integers(k, size=k)
            j = (i + rng.integers(1, k, size=k)) % k
            delta = x[other[i]] - x[other[j]]
            delta[:, s.angles] = (delta[:, s.angles] + np.pi) % TAU - np.pi
            mode = rng.choice(3, size=k, p=[0.67, 0.21, 0.12])
            independent = mode == 2
            local = mode == 1
            # A state-independent choice of pilot covariance keeps this move symmetric.
            u = rng.choice(len(ref.p), p=ref.p)
            delta[local] = np.sqrt(2.0) * rng.standard_normal((local.sum(), d)) @ ref.L[u].T
            mask = choose_blocks(s, rng.random(k))
            mult = 2.38 / np.sqrt(2.0 * mask.sum(1))
            v = rng.random(k)
            mult[v < 0.38] *= 0.37
            mult[v > 0.94] = 1.0
            z = x[a] + mask * (delta * mult[:, None] + eps * rng.standard_normal((k, d)))
            center_on(z, mid, s.angles)
            z[independent] = ref.draw(rng, independent.sum())
            lnew = density(s, z, mid)
            need = np.isfinite(lnew) & ((beta < 1.0) | independent)
            qnew = np.zeros(k)
            # At the final temperature the q ratio cancels in symmetric moves.
            # Keep q current for later independence proposals in this same sweep.
            if beta == 1.0:
                lq[a[independent]] = ref.log(x[a[independent]])
            qnew[need] = ref.log(z[need])
            prop = (1.0 - beta) * (qnew - lq[a])
            prop[independent] = -beta * (qnew[independent] - lq[a[independent]])
            accept = np.log(rng.random(k)) < beta * (lnew - lp[a]) + prop
            take = a[accept]
            x[take] = z[accept]
            lp[take] = lnew[accept]
            lq[take] = qnew[accept]
            accepts += np.bincount(mode[accept], minlength=3)
            total += np.bincount(mode, minlength=3)
    return accepts / np.maximum(total, 1)


def progress(s, x, ancestor, stage, seed, tag, run):
    p, _ = s.decode(x)
    star = np.random.default_rng([*seed, stage]).normal(*HOST[HD], len(x))
    v = derive(p, star)
    mass = v["mj"]
    age = v["period_yr"]
    wide = (mass >= 10.0) & (mass < 20.0) & (v["au"] >= 5.0) & (v["au"] < 20.0)
    counts = np.bincount(ancestor)
    head = dict(
        hd=HD,
        mode=tag,
        run=run,
        stage=stage,
        particles=len(p),
        unique=len(np.unique(x[:, 0])),
        lineages=np.count_nonzero(counts),
        largest_family=counts.max() / len(p),
        in_both=wide.mean(),
        high_mass=(mass > 40.0).mean(),
        long_period=(age > 180.0).mean(),
        sd_e=np.std(p[:, 1]),
    )
    for key, vals in dict(period_yr=age, e=p[:, 1], mj=mass).items():
        head.update({key + "_" + c: q for c, q in quant(vals).items()})
    return head


def anneal(s, tag, chains, run, n, steps, cold):
    start = time.monotonic()
    seed = [2026122456, HD, list(MODES).index(tag), run]
    rng = np.random.default_rng(seed)
    # Vary the reference density between repeats. Each has full support.
    k = (18, 30, 30, 18)[run % 4]
    mid, mix = proposal(s, chains[run % len(chains)], [*seed, 1], k)
    ref = Reference(mix)
    x, lq = mixture_draw(mix, n, rng)
    np.testing.assert_allclose(ref.log(x), lq, rtol=1.0e-10, atol=1.0e-9)
    lp = density(s, x, mid)
    valid = np.isfinite(lp)
    if valid.mean() < 0.1:
        raise ValueError("Check pilot coverage")
    logz = np.log(valid.mean())
    parent = shuffle(valid.astype(float), rng)
    x, lp, lq = x[parent], lp[parent], lq[parent]
    beta = 0.0
    rows = []
    for count in range(1, 101):
        next_beta, w, increment, ess = temperature(beta, lp - lq)
        logz += increment
        gp = shuffle(w, rng)
        x, lp, lq, parent = x[gp], lp[gp], lq[gp], parent[gp]
        rates = transition(s, mid, ref, x, lp, lq, next_beta, steps, rng)
        base = progress(s, x, parent, count, seed, tag, run)
        rows.append(
            dict(
                **base,
                beta=next_beta,
                updates=steps,
                ess_step=ess,
                max_step=w.max(),
                log_int=logz,
                components=k,
                init_valid=valid.mean(),
                de=rates[0],
                local=rates[1],
                independent=rates[2],
            )
        )
        beta = next_beta
        print(
            tag,
            run,
            count,
            round(beta, 5),
            np.round(
                [
                    ess,
                    w.max(),
                    logz,
                    *rates,
                    base["period_yr_p50"],
                    base["e_p50"],
                    base["mj_p50"],
                    base["in_both"],
                    base["largest_family"],
                ],
                5,
            ),
            "elapsed",
            round(time.monotonic() - start, 1),
            flush=True,
        )
        if beta == 1.0:
            break
    if beta != 1.0:
        raise ArithmeticError("Unfinished temperature sequence")
    rates = transition(s, mid, ref, x, lp, lq, 1.0, cold, rng)
    np.testing.assert_allclose(lp, s.density(x), rtol=1.0e-10)
    last = progress(s, x, parent, count + 1, seed, tag, run)
    rows.append(
        dict(
            **last,
            beta=1.0,
            updates=cold,
            ess_step=n,
            max_step=1.0 / n,
            log_int=logz,
            components=k,
            init_valid=valid.mean(),
            de=rates[0],
            local=rates[1],
            independent=rates[2],
        )
    )
    print(
        "Final",
        tag,
        run,
        "log integral",
        round(logz, 4),
        "period, e, mass, box",
        np.round([last[k] for k in ("period_yr_p50", "e_p50", "mj_p50", "in_both")], 5),
        "elapsed",
        round(time.monotonic() - start, 1),
        flush=True,
    )
    return s.decode(x)[0], pd.DataFrame(rows)


def compute(lib, folder, out, modes, first, reps, particles, steps, cold):
    out.mkdir(exist_ok=True, parents=True)
    for tag in modes:
        s = System(HD, lib, **MODES[tag])
        chains, _ = read(folder, tag, HD)
        for run in range(first, first + reps):
            p, rows = anneal(s, tag, chains, run, particles, steps, cold)
            file = out / f"{tag}_{run}.npz"
            np.savez_compressed(file, p=p)
            write(rows, tag + "_" + str(run), out)


def combine(
    folder,
    out,
    drawdir,
    *,
    tags=("gaps", "joint"),
    first=0,
    particles=8192,
    steps=8,
    cold=24,
    name="bridge",
):
    """Validate, then pool equally the four independent endpoints per data set."""
    rows = []
    products = {}
    for tag in tags:
        product = {}
        for index in range(4):
            run = first + index
            k = (18, 30, 30, 18)[run % 4]
            base = folder / f"{tag}_{run}"
            stages = pd.read_table(base.with_suffix(".tsv"))
            with np.load(base.with_suffix(".npz")) as a:
                z = a["p"]
            n = len(stages)
            if (
                n < 2
                or not np.all(stages.run == run)
                or not np.all(stages["mode"] == tag)
                or not np.all(stages.hd == HD)
                or not np.all(stages.components == k)
                or not np.all(stages.particles == particles)
                or z.shape != (particles, 20)
                or not np.isfinite(z).all()
                or not np.array_equal(stages.stage, np.arange(1, n + 1))
                or not np.all(stages.updates[:-1] == steps)
                or stages.updates.iloc[-1] != cold
                or not np.all(stages.beta.iloc[-2:] == 1.0)
                or not np.all(np.diff(stages.beta[:-1]) > 0.0)
                or not np.all(stages.ess_step >= 0.729999 * particles)
                or not np.all(stages.max_step <= 0.00300001)
                or stages.log_int.iloc[-1] != stages.log_int.iloc[-2]
            ):
                raise ValueError("Incomplete annealing run " + str(base))
            seed = [2026122456, HD, list(MODES).index(tag), run, n]
            h = np.random.default_rng(seed).normal(*HOST[HD], len(z))
            v = derive(z, h)
            box = (v["mj"] >= 10.0) & (v["mj"] < 20.0) & (v["au"] >= 5.0) & (v["au"] < 20.0)
            last = stages.iloc[-1]
            np.testing.assert_allclose(
                [last.period_yr_p50, last.e_p50, last.mj_p50, last.in_both, last.sd_e],
                [
                    np.median(v["period_yr"]),
                    np.median(z[:, 1]),
                    np.median(v["mj"]),
                    box.mean(),
                    np.std(z[:, 1]),
                ],
                rtol=1.0e-8,
            )
            rows.append(stages)
            product["s" + str(index)] = z
        products[tag] = product
    if drawdir is not None:
        drawdir.mkdir(parents=True, exist_ok=True)
        for tag, p in products.items():
            np.savez_compressed(drawdir / f"draws_{tag}_{HD}.npz", **p)
    write(pd.concat(rows, ignore_index=True), name, out)
    return products


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path)
    p.add_argument(
        "--collect",
        type=Path,
        help="Read completed runs from this path and write pooled draws to --folder",
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "chains")
    p.add_argument("--modes", nargs="+", default=["gaps", "joint"], choices=["gaps", "joint"])
    for key, val in dict(first=0, reps=4, particles=8192, steps=8, cold=24).items():
        p.add_argument("--" + key, type=int, default=val)
    args = p.parse_args()
    collect = vars(args).pop("collect")
    if collect is None:
        if args.lib is None:
            p.error("Computing the annealing runs requires --lib")
        compute(**vars(args))
    else:
        if args.folder == INPUT / "chains":
            p.error("Collection requires an explicit --folder for the final draws")
        combine(collect, args.out, args.folder)
