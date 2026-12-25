"""Continuous apparent peak drift and robustness to stellar mass assignment."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import xlogy

from audit import observed, OUTPUT, groups, band, log_radius, write, require
from frames import raw, DEFAULT_ARCHIVE
from native import MJ, dark_mass
from model import attach_strata, PERIOD_EDGES

# A descriptive modal regression on detected orbits. It does not invert selection.
WIDTH = 0.075


def xy(d):
    return (
        np.log10(d.host_msun.to_numpy()),
        log_radius(d.days.to_numpy(), d.host_msun.to_numpy(), d.mass_mj.to_numpy()) + np.log10(2.7),
    )


def objective(ab, x, y, width=WIDTH):
    alpha, b = ab
    u = y - b - alpha * x
    weights = np.exp(-0.5 * (u / width) ** 2)
    diff = weights * u / width ** 2
    return -weights.mean(), -np.array([np.mean(diff * x), np.mean(diff)])


def point(d, width=WIDTH):
    x, y = xy(d)
    res = []
    for a in [-0.4, 1.0 / 3, 1.0, 2.0]:
        for b in [np.percentile(y - a * x, p) for p in (25, 50, 75)]:
            r = minimize(
                objective,
                [a, b],
                args=(x, y, width),
                method="L-BFGS-B",
                jac=True,
                bounds=[(-2.0, 3.0), (-1.0, 1.5)],
                options=dict(ftol=1.0e-14, gtol=1.0e-10),
            )
            if r.success or np.linalg.norm(r.jac) < 1.0e-6:
                res.append(r)
    require(len(res), "Modal maximization failed")
    ans = min(res, key=lambda r: r.fun)
    return ans.x, -ans.fun


def align(x, y, mult, start, width=WIDTH, limit=80):
    """Fit all bootstrap samples by iterated weighted straight lines."""
    n = len(mult)
    a, b = np.broadcast_to(start, (n, 2)).T.copy()
    dx = np.inf
    for step in range(limit):
        w = np.exp(-0.5 * ((y - a[:, None] * x - b[:, None]) / width) ** 2) * mult
        ws = w.sum(axis=1)
        sx = (w * x).sum(axis=1) / ws
        sy = (w * y).sum(axis=1) / ws
        xx = (w * x * x).sum(axis=1) / ws - sx * sx
        cross = (w * x * y).sum(axis=1) / ws - sx * sy
        a1 = np.clip(cross / xx, -2.0, 3.0)
        b1 = sy - a1 * sx
        dx = np.maximum(abs(a1 - a), abs(b1 - b))
        a, b = a1, b1
        if np.max(dx) < 1.0e-7:
            break
    return np.column_stack([a, b, dx])


def sample(d, ab, width, rng, rep, sky=False):
    x, y = xy(d)
    labels = d.sky.to_numpy() if sky else np.arange(len(d))
    keys, j = np.unique(labels, return_inverse=True)
    require(len(keys) > 1, "One resampling cluster")
    weights = rng.multinomial(len(keys), np.ones(len(keys)) / len(keys), size=rep)
    out = []
    for offset in range(0, rep, 128):
        w = weights[offset : offset + 128, j]
        out.append(align(x, y, w, ab, width))
    a = np.vstack(out)
    # Backstop non-converged draws with a direct maximization from the last iterate.
    for k in np.flatnonzero(a[:, 2] > 1e-5):
        ix = np.repeat(np.arange(len(d)), weights[k, j])
        result = minimize(
            objective,
            a[k, :2],
            args=(x[ix], y[ix], width),
            method="L-BFGS-B",
            jac=True,
            bounds=[(-2.0, 3.0), (-1.0, 1.5)],
        )
        require(np.isfinite(result.fun), "Invalid bootstrap fit")
        a[k, :2] = result.x
    require(np.isfinite(a).all(), "Undefined bootstrap coefficients")
    return a


def mass_swap():
    """Change the assumed host mass, keep the fitted f(M) fixed and recut."""
    d, g = raw(DEFAULT_ARCHIVE)
    z = d[d.o_ok & d.clean & d.o_flag_bits.eq(0) & d.d.le(500)].copy()
    z = z[z.index.isin(g.index)].sort_index()
    z["new_m"] = g.m1_msun.reindex(z.index)
    m = z.om / MJ
    f = m ** 3 / (m + z.M1) ** 2
    z["new_comp"] = [dark_mass(v, t) for v, t in zip(f, z.new_m)]
    old = z.M1.between(0.6, 1.4) & z.om.ge(5) & z.om.lt(20)
    new = z.new_m.between(0.6, 1.4) & z.new_comp.ge(5) & z.new_comp.lt(20)
    require(old.sum() == 204, "Unexpected GOLD overlap")

    def view(q, alt):
        a = z[q]
        k, v = ("new_m", "new_comp") if alt else ("M1", "om")
        return pd.DataFrame(
            dict(
                source_id=a.index,
                host_msun=a[k],
                mass_mj=a[v],
                days=a.o_P,
                sky=a.index.to_numpy() >> 59,
            )
        ).reset_index(drop=True)

    o1, o2, n2 = view(old, False), view(old, True), view(new, True)
    summary = []
    for name, q in [("overlap", o1), ("mass_replaced", o2), ("reselected", n2)]:
        a = groups(q.host_msun)
        row = dict(
            sample=name,
            n=len(q),
            low=int(np.sum(a == "low")),
            mid=int(np.sum(a == "mid")),
            high=int(np.sum(a == "high")),
            centre=int(np.sum(band(q.days, q.host_msun, q.mass_mj) == "centre")),
            gain=len(set(q.source_id) - set(o1.source_id)),
            lost=len(set(o1.source_id) - set(q.source_id)),
            median_host=q.host_msun.median(),
            median_comp=q.mass_mj.median(),
        )
        summary.append(row)
    return o1, o2, n2, summary


def shuffled(d, rep):
    """Check period independence within alternative nuisance strata, including sparse bins."""
    zr = attach_strata(d, "target", True)
    relative = zr.stratum.to_numpy() % 2
    host = np.searchsorted([0.8, 1.0], d.host_msun.to_numpy(), side="right")
    col = np.searchsorted(PERIOD_EDGES, d.days, side="right")
    k = len(PERIOD_EDGES) + 1
    out = []
    for name, strata in [
        ("none", np.zeros(len(d), int)),
        ("relative_sensitivity", relative),
        ("common_sensitivity", pd.qcut(d.sensitivity, 3, labels=False).to_numpy()),
        (
            "companion_distance",
            3 * (d.mass_mj.to_numpy() >= 10).astype(int)
            + np.digitize(d.distance_pc.to_numpy(), [100, 200]),
        ),
    ]:
        rng = np.random.default_rng(261223112)
        value = np.zeros(rep + 1)
        for grp in np.unique(strata):
            keep = strata == grp
            n = int(keep.sum())
            c = col[keep]
            g = host[keep]
            # Expected cell counts are fixed across all permutations.
            mu = (
                np.bincount(g, minlength=3)[:, None] * np.bincount(c, minlength=k)[None, :] / n
            ).ravel()
            for start in range(0, rep + 1, 256):
                t = min(rep + 1 - start, 256)
                p = rng.permuted(np.broadcast_to(c, (t, n)), axis=1)
                if start == 0:
                    p[0] = c
                code = k * g + p + np.arange(t)[:, None] * 3 * k
                tab = np.bincount(code.ravel(), minlength=t * 3 * k).reshape(t, 3 * k)
                value[start : start + t] += 2 * (xlogy(tab, tab) - xlogy(tab, mu)).sum(axis=1)
        exceed = (value[1:] >= value[0] - 1.0e-10).sum()
        out.append(
            dict(
                strata=name,
                groups=len(np.unique(strata)),
                n=len(d),
                deviance=value[0],
                exceed=exceed,
                replicates=rep,
                tail=(1 + exceed) / (rep + 1),
                ref_median=np.median(value[1:]),
                ref_p95=np.quantile(value[1:], 0.95),
            )
        )
    return out


def run(dest, rep, perms):
    d = observed()
    o1, o2, n2, mass = mass_swap()
    write(mass, "mass_recut", dest)
    write(shuffled(d, perms), "shuffle_checks", dest)
    samples = [
        ("primary", d, WIDTH),
        ("narrow", d, 0.05),
        ("broad", d, 0.10),
        ("outside_gold", d[~d.in_gold], WIDTH),
        ("lower_mass", d[d.mass_mj < 10], WIDTH),
        ("upper_mass", d[d.mass_mj >= 10], WIDTH),
        ("common_q", d[d.q.ge(5 / (0.6 * MJ)) & d.q.lt(20 / (1.4 * MJ))], WIDTH),
        ("overlap", o1, WIDTH),
        ("mass_replaced", o2, WIDTH),
        ("reselected", n2, WIDTH),
    ]
    rows = []
    for j, (name, x, width) in enumerate(samples):
        ab, score = point(x, width)
        row = dict(
            sample=name,
            n=len(x),
            width=width,
            alpha=ab[0],
            centre_au=10 ** ab[1],
            score=score,
            stars_above1=int(x.host_msun.ge(1).sum()),
        )
        if j <= 6:
            rng = np.random.default_rng(231204 + j)
            for col, cluster in [("host", False), ("sky", True)]:
                arr = sample(x, ab, width, rng, rep, cluster)
                row[col + "_lo"], row[col + "_hi"] = np.quantile(arr[:, 0], [0.025, 0.975])
                row[col + "_centre_lo"], row[col + "_centre_hi"] = 10 ** np.quantile(
                    arr[:, 1], [0.025, 0.975]
                )
                row[col + "_fallbacks"] = int((arr[:, 2] > 1.0e-5).sum())
                row[col + "_draws"] = rep
        rows.append(row)
        print(name, "slope", round(ab[0], 4), "centre", round(10 ** ab[1], 3), flush=True)
    write(rows, "apparent_scaling", dest)
    bysky = []
    for cell in sorted(d.sky.unique()):
        sub = d[d.sky.ne(cell)]
        par, val = point(sub)
        bysky.append(
            dict(omitted=cell, n=len(sub), alpha=par[0], centre_au=10 ** par[1], score=val)
        )
    write(bysky, "sky_omissions", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4000)
    p.add_argument("--perms", type=int, default=20000)
    args = p.parse_args()
    run(args.out, args.rep, args.perms)
