"""Test the nominal central excess separately in the three mass groups."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import BANDS, GROUPS, P0, OUTPUT, band, observed, require, write
from native import MJ
from guard import multinomial_matrix
from model import NULL_LAWS, LAW, Response, attach_strata, selected
from peaks import BW, multiple_modes
from volume import VOLUME
from volume_catalogue import sample_frame, observed as counted
from volume_nss import add_nss, solutions
from volume_power import strata, trials

LAWS = NULL_LAWS + tuple(
    LAW[k]
    for k in (
        "linear_x2",
        "linear_x5",
        "linear_peak_only",
        "quadratic_x5",
        "flat_joint",
        "linear_x2_joint",
    )
)


def reference(x):
    return P0 * np.sqrt(
        x.host_msun.to_numpy() ** 3 / (x.host_msun.to_numpy() + x.mass_mj.to_numpy() / MJ)
    )


def reassign(d, tag, n=10000):
    """Shuffle periods only, as in the host_mass study, and retain the full joint null."""
    p = d.days.to_numpy()
    p0 = reference(d)
    code = 3 * np.digitize(d.mass_mj, [10.0]) + np.digitize(d.distance_pc, [100.0, 200.0])
    blocks = [np.flatnonzero(code == v) for v in np.unique(code)]
    rng = np.random.default_rng(30798)
    groups = np.column_stack(
        [d.group.eq(g) for g in GROUPS] + [np.ones(len(d), dtype=bool)]
    ).astype(int)
    out = []
    for b in (0.075, 0.05, 0.10):
        lo, hi = p0 * 10.0 ** (-1.5 * b), p0 * 10.0 ** (1.5 * b)
        actual = ((p >= lo) & (p < hi)).astype(int) @ groups
        prob = np.zeros(len(d))
        for j in blocks:
            pool = np.sort(p[j])
            prob[j] = (np.searchsorted(pool, hi[j]) - np.searchsorted(pool, lo[j])) / len(j)
        mu = prob @ groups
        sims = []
        for i in range(0, n, 250):
            m = min(250, n - i)
            a = np.empty((m, len(d)))
            for j in blocks:
                a[:, j] = rng.permuted(np.broadcast_to(p[j], (m, len(j))), axis=1)
            sim = ((a >= lo) & (a < hi)).astype(int) @ groups
            sims.append(sim)
        s = np.vstack(sims)
        sd = np.std(s, axis=0)
        require(
            np.all(sd > 0.0) and np.all(abs(s.mean(0) - mu) < 6.0 * sd / np.sqrt(n)),
            "Permutation means changed",
        )
        top = ((s - mu) / sd)[:, :3].max(1)
        for j, g in enumerate((*GROUPS, "all")):
            tail = (1.0 + np.count_nonzero(s[:, j] >= actual[j])) / (n + 1)
            z = (actual[j] - mu[j]) / sd[j]
            simultaneous = (
                (1.0 + np.count_nonzero(top >= z - 1.0e-12)) / (n + 1) if j < 3 else np.nan
            )
            l, m, h = np.quantile(s[:, j], [0.025, 0.5, 0.975])
            out.append(
                dict(
                    case=tag,
                    group=g,
                    width=b,
                    n=groups[:, j].sum(),
                    central=actual[j],
                    expected=mu[j],
                    lo=l,
                    median=m,
                    hi=h,
                    replicates=n,
                    excess=actual[j] - mu[j],
                    sd=sd[j],
                    upper=tail,
                    max_upper=simultaneous,
                )
            )
    return out


def fine_bins(a, rep):
    d = add_nss(a[a.colour_delta.abs().le(0.15)], solutions(VOLUME))
    edges = [0.0, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, np.inf]
    out = []
    rng = np.random.default_rng(261223065)
    radius_rng = np.random.default_rng(261223066)
    for label, sel in (("OO", d.selected), ("NSS", d.nss_candidate & d.nss_significance.ge(5.0))):
        for lo, hi in zip(edges[:-1], edges[1:]):
            mask = d.host_msun.ge(lo) & d.host_msun.lt(hi)
            q = d[mask & sel].copy()
            if label == "NSS":
                q["mass_mj"] = q.nss_mj
                q["days"] = q.nss_period
            p = q.days.to_numpy()
            bins = band(p, q.host_msun, q.mass_mj)
            s = reference(q)
            v = multiple_modes(rng.choice(p, (rep, len(p))))
            rho = (p / s) ** (2.0 / 3.0)
            med = np.median(radius_rng.choice(rho, (rep, len(rho))), axis=1)
            out.append(
                dict(
                    pipeline=label,
                    stellar_lo=lo,
                    stellar_hi=hi,
                    primary=lo >= 0.6 and hi <= 1.4,
                    parent=mask.sum(),
                    n=len(q),
                    median_mass=q.host_msun.median(),
                    median_days=np.median(p),
                    nominal_median=np.median(s),
                    median_scaled_radius=np.median(rho),
                    scaled_lo=np.quantile(med, 0.025),
                    scaled_hi=np.quantile(med, 0.975),
                    mode=multiple_modes(p[None])[0],
                    lo=np.quantile(v, 0.025),
                    hi=np.quantile(v, 0.975),
                    **{k: int((bins == k).sum()) for k in BANDS}
                )
            )
    return out


def observations():
    a = sample_frame()[0]
    x = attach_strata(observed(), "target", True)
    y = counted(a)
    y["distance_pc"] = 1000.0 / y.parallax
    y["stratum"] = strata(y, True)
    return a, dict(target=x.sort_values("source_id"), survey=y.sort_values("source_id"))


def bin_code(b, p):
    j = pd.Index(BANDS).get_indexer(b)
    require((j >= 0).all(), "Unassigned fitted orbit")
    y = np.log10(np.asarray(p) / 1400.0)
    return 2 * j + ((y >= -BW) & (y < BW)).astype(int)


def metrics(counts):
    # Fitted radial bins below, inner, central, outer and above, split by period membership.
    both = counts.reshape(*counts.shape[:-1], 5, 2)
    central = both[..., 2, :].sum(-1)
    side = both[..., [1, 3], :].sum((-2, -1))
    fixed = both[..., 1].sum(-1)
    return {"centre": central, "adjacent": central - 0.5 * side, "over_fixed": central - fixed}


def summarize(d, x, tag, noise, rep, seed):
    sizes = np.bincount(d.stratum, minlength=6)
    raw = np.bincount(
        d.stratum.to_numpy() * 10 + bin_code(d.fit_band, d.days), minlength=60
    ).reshape(3, 2, 10)
    truth = metrics(raw.sum(1))
    w = Response(x, 6)
    b = bin_code(x.fit_band, x.period_days)
    results = []
    for i, law in enumerate(LAWS):
        weights = w.weight(law)
        # A common donor multiplier covers all periods and companion masses on that star.
        sim = np.zeros((rep, 3, 10), dtype=int)
        exact = np.zeros((3, 10))
        for c, n in enumerate(sizes):
            choose = x.stratum.eq(c).to_numpy()
            keys, idx = np.unique(x.star.to_numpy()[choose], return_inverse=True)
            matrix = np.bincount(
                10 * idx + b[choose], weights=weights[choose], minlength=10 * len(keys)
            ).reshape(-1, 10)
            r = np.random.default_rng([202612247, seed, i, c])
            p = r.exponential(size=(rep, len(keys))) @ matrix
            p /= p.sum(1)[:, None]
            sim[:, c // 2] += multinomial_matrix(r, p[:, None, :], [n])
            exact[c // 2] += matrix.sum(0) * n / matrix.sum()
        require(
            np.array_equal(sim.sum(-1), np.broadcast_to(sizes.reshape(3, 2).sum(1), (rep, 3))),
            "Group totals changed",
        )
        pred = metrics(exact)
        for key, y in metrics(sim).items():
            for j, g in enumerate(GROUPS):
                t = truth[key][j]
                v = y[:, j]
                l, m, h = np.quantile(v, [0.025, 0.5, 0.975])
                results.append(
                    dict(
                        case=tag,
                        noise=noise,
                        law=law.name,
                        group=g,
                        metric=key,
                        n=raw[j].sum(),
                        observed=t,
                        predicted=pred[key][j],
                        replicates=rep,
                        mean=v.mean(),
                        lo=l,
                        median=m,
                        hi=h,
                        upper=(1.0 + np.count_nonzero(v >= t)) / (rep + 1.0),
                        lower=(1.0 + np.count_nonzero(v <= t)) / (rep + 1.0),
                    )
                )
    return results


def run(dest, rep, measured):
    a, obs = observations()
    write(fine_bins(a, 4096), "volume_fine", dest)
    checks = []
    for name, d in obs.items():
        checks.extend(reassign(d, name))
    write(checks, "local_shuffle", dest)
    print(pd.DataFrame(checks).query("width==.075").round(4).to_string(index=False), flush=True)
    if measured:
        return
    results = []
    z = trials()
    for j, (name, d) in enumerate(obs.items()):
        for i, noise in enumerate(("synthetic", "residual")):
            if name == "target":
                x = selected("target", noise, split=True)
            else:
                x = z[z.selected & z.noise.eq(noise)].copy()
                x["stratum"] = strata(x, True)
            results.extend(summarize(d, x, name, noise, rep, 2 * j + i))
            print(name, noise, "done", flush=True)
    write(results, "local_prediction", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=8192)
    p.add_argument("--measured", action="store_true")
    a = p.parse_args()
    run(a.out, a.rep, a.measured)
