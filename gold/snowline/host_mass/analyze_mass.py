"""Does the concentration of detected orbits move with host mass? Offline checks."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "eccentricity"))
from catalogue import DEFAULT_ARCHIVE, classify, raw, require, select  # noqa: E402
from analyze import M_EDGES, P_EDGES, NOISE, paired_table, pilot  # noqa: E402

BASE = "oo_5_20"
EXPANDED = "oo_0.8_23"
GROUPS = ("low", "mid", "high")
CUTS = (.8, 1.)
CENTRE = .075
MJ = 1047.35
P0 = 365.25 * 2.7**1.5
N_BOOT = 10000
N_SHUFFLE = 10000
N_PRED = 2000
MODELS = ("period", "linear", "radius", "quadratic")


def prepare(d, cuts=CUTS):
    x = classify(d.sort_values("source_id").reset_index(drop=True))
    require(len(cuts) == 2 and cuts[0] < cuts[1], "Two increasing stellar mass breaks required")
    x["group"] = np.array(GROUPS)[np.searchsorted(cuts, x.host_msun, side="right")]
    x["p_snow"] = P0*np.sqrt(x.host_msun**3 / (x.host_msun + x.mass_mj/MJ))
    x["ratio"] = x.a_au/(2.7*x.host_msun)
    return x


def within(d, a=5., b=20.):
    return d[d.mass_mj.ge(a) & d.mass_mj.lt(b) & d.host_msun.between(.6, 1.4)
             & d.distance_pc.le(500)].copy()


def samples(s, g):
    z = s[s.flag_bits.eq(0)].copy()
    x = within(z)
    require(len(x) == 461 and len(z) == 638, "Wrong input population")
    gold = g.reset_index().rename(columns={"m1_msun": "host_msun", "m2_dark_mjup": "mass_mj",
                                          "period_days": "days"})
    paired = x[x.pair & x.nss_mass_mj.ge(5) & x.nss_mass_mj.lt(20)]
    nss = paired.assign(mass_mj=paired.nss_mass_mj, days=paired.nss_days)
    # Limit q so 5 <= m < 20 for every host mass in [0.6,1.4].
    common = x[x.q.ge(5/(.6*MJ)) & x.q.lt(20/(1.4*MJ))]
    yield BASE, x, CUTS
    yield EXPANDED, z, CUTS
    yield "oo_4_10", within(z, 4, 10), CUTS
    yield "oo_5_10", within(z, 5, 10), CUTS
    yield "oo_10_20", within(z, 10, 20), CUTS
    yield "oo_outside_gold", x[~x.in_gold], CUTS
    yield "oo_within_200pc", x[x.distance_pc <= 200], CUTS
    yield "oo_common_q", common, CUTS
    yield "oo_equal_thirds", x, tuple(x.host_msun.quantile([1/3, 2/3]))
    yield "oo_paired", paired, CUTS
    yield "nss_paired", nss, CUTS
    # The GOLD working list has 89 blank distances here. P and both masses are complete.
    gold = gold[gold.mass_mj.ge(5) & gold.mass_mj.lt(20) & gold.host_msun.between(.6, 1.4)]
    require(len(gold) == 447 and gold.distance_pc.isna().sum() == 89, "Unexpected GOLD coverage")
    yield "gold_5_20", gold, CUTS
    yield "gold_known_distance", gold[gold.distance_pc.notna()], CUTS
    yield "gold_proxy_flag", gold[gold.approx_full_period_signal], CUTS


def offsets(d):
    """Residuals in log10 radius for four scales, all with the same log-period Jacobian."""
    u, lm = np.log10(d.a_au.to_numpy()/2.7), np.log10(d.host_msun.to_numpy())
    return np.column_stack([(2/3)*np.log10(d.days.to_numpy()/P0), u-lm, u, u-2*lm])


def bootstrap_medians(x, rng, n=N_BOOT):
    v = x[["days", "p_snow", "ratio"]].to_numpy()
    result = np.empty((n, 3))
    for start in range(0, n, 250):
        b = min(n-start, 250)
        indices = rng.integers(len(x), size=(b, len(x)))
        result[start:start+b] = np.median(v[indices], axis=1)
    return result


def summarize(name, d, cuts):
    rows, extremes = [], []
    medians, boots = {}, {}
    rng = np.random.default_rng(261230798)
    for group in GROUPS:
        x = d[d.group == group]
        require(len(x) >= 5, "Insufficient support for stellar bin " + name + "/" + group)
        centres = np.abs(offsets(x)) < CENTRE
        counts = dict(zip(MODELS, centres.sum(0)))
        n = len(x)
        inner, centre, outer = [x.linear.eq(k).sum() for k in ("inner", "centre", "outer")]
        require(centre == counts["linear"] and counts["period"] == x.period.eq("centre").sum(),
                "Band calculation inconsistent")
        m = x[["days", "p_snow", "ratio"]].median().to_numpy()
        b = bootstrap_medians(x, rng)
        medians[group], boots[group] = m, b
        q025, q975 = np.quantile(b, [.025, .975], axis=0)
        rows.append(dict(sample=name, group=group, cut1=cuts[0], cut2=cuts[1], n=n,
                         inner=inner, centre=centre, outer=outer, beyond=n-inner-centre-outer,
                         centre_fraction=centre/n, fixed_period=counts["period"],
                         fixed_radius=counts["radius"], quadratic=counts["quadratic"],
                         both=np.sum(centres[:, 0] & centres[:, 1]),
                         median_host_msun=x.host_msun.median(), median_mj=x.mass_mj.median(),
                         known_distances=x.distance_pc.count(), median_pc=x.distance_pc.median(), median_a_au=x.a_au.median(),
                         median_days=m[0], days_lo=q025[0], days_hi=q975[0],
                         snow_days=m[1], snow_lo=q025[1], snow_hi=q975[1],
                         median_ratio=m[2], ratio_lo=q025[2], ratio_hi=q975[2]))
    # Paired predictions and measurements for each host. Compare separate medians.
    def ratio(a, b):
        r = a/b
        return np.stack([r[..., 0], r[..., 1], r[..., 0]/r[..., 1], r[..., 2]], axis=-1)

    r = ratio(medians["high"], medians["low"])
    lo, hi = np.quantile(ratio(boots["high"], boots["low"]), [.025, .975], axis=0)
    for label, v, l, h in zip(["days", "snow_days", "relative_to_prediction", "a_over_snow"], r, lo, hi):
        extremes.append(dict(sample=name, quantity=label, high_over_low=v, lo=l, hi=h))
    return rows, extremes


def permutation_test(name, d, n=N_SHUFFLE):
    """Reassign only measured periods. Controls for detected-sample marginals, not selection."""
    p = d.days.to_numpy()
    p_snow = d.p_snow.to_numpy()
    groups = [d.group.eq(g).to_numpy() for g in GROUPS] + [np.ones(len(d), dtype=bool)]
    mass_edges = [4, 10] if name == EXPANDED else [10]
    cell = 3*np.digitize(d.mass_mj, mass_edges) + np.digitize(d.distance_pc, [100, 200])
    output = []
    for label, key, seed in [("global", np.zeros(len(d)), 1222),
                             ("mass_distance", cell, 30798)]:
        rng = np.random.default_rng(seed)
        sets = [np.flatnonzero(key == c) for c in np.unique(key)]
        for half in [CENTRE, .05, .10]:
            bounds = np.array([10**(-1.5*half), 10**(1.5*half)])[:, None] * p_snow
            obs = (p >= bounds[0]) & (p < bounds[1])
            # Conditional expectation is available exactly. Shuffling supplies a reference range.
            expect = np.empty(len(p))
            for j in sets:
                ij = np.searchsorted(np.sort(p[j]), bounds[:, j], side="left")
                expect[j] = (ij[1]-ij[0])/len(j)
            counts = np.empty((n, len(groups)), dtype=int)
            for start in range(0, n, 250):
                k = min(n-start, 250)
                pp = np.empty((k, len(d)))
                for j in sets:
                    pp[:, j] = rng.permuted(np.broadcast_to(p[j], (k, len(j))), axis=1)
                hit = (pp >= bounds[0]) & (pp < bounds[1])
                counts[start:start+k] = np.column_stack([hit[:, keep].sum(1) for keep in groups])
            for i, (g, keep) in enumerate(zip([*GROUPS, "all"], groups)):
                actual = int(obs[keep].sum())
                lo, med, hi = np.quantile(counts[:, i], [.025, .5, .975])
                output.append(dict(sample=name, shuffle=label, half_dex=half, group=g,
                                   hosts=sum(keep), observed=actual, expected=expect[keep].sum(),
                                   lo=lo, median=med, hi=hi,
                                   tail=np.mean(counts[:, i] >= actual)))
    return output


def holdout(name, d):
    """Fit a common location and a kernel density on the other two mass ranges."""
    ix = np.array([GROUPS.index(g) for g in d.group])
    a = offsets(d)
    err = np.zeros_like(a)
    logp = {h: np.zeros_like(a) for h in (.04, CENTRE, .10)}
    for i in range(3):
        train, test = a[ix != i], a[ix == i]
        # The median minimizes mean absolute error. Convert radius residuals to log period.
        err[ix == i] = 1.5*np.abs(test - np.median(train, axis=0))
        for h in logp:
            diff = (test[:, None, :] - train[None, :, :])/h
            logp[h][ix == i] = (logsumexp(-.5*diff**2, axis=1)
                                 - np.log(len(train)*1.5*h*np.sqrt(2*np.pi)))
    rows, scores = [], []
    for i, group in enumerate([*GROUPS, "all"]):
        test = (ix == i) if group != "all" else np.ones(len(d), dtype=bool)
        for j, model in enumerate(MODELS):
            rows.append(dict(sample=name, held_out=group, n=int(test.sum()), model=model,
                             mae_log10_period=err[test, j].mean(),
                             vs_period=(err[test, j]-err[test, 0]).mean()))
            for h in logp:
                lp = logp[h]
                scores.append(dict(sample=name, held_out=group, n=int(test.sum()), model=model,
                                   width_dex=h, log_score=lp[test, j].mean(),
                                   vs_period=(lp[test, j]-lp[test, 0]).mean()))
    return rows, scores


def uncertainty(name, d, n=N_PRED):
    """Resample stars in each mass group. Every fold is retrained within each draw."""
    rng = np.random.default_rng(37650)
    x = [offsets(d[d.group == g])[:, :2] for g in GROUPS]
    counts = [len(v) for v in x]
    out = np.empty((n, 4))
    for start in range(0, n, 100):
        k = min(n-start, 100)
        draws = [v[rng.integers(len(v), size=(k, len(v)))] for v in x]
        for i in range(3):
            train = np.concatenate([v for j, v in enumerate(draws) if j != i], axis=1)
            med = np.median(train, axis=1)
            mae = 1.5*np.abs(draws[i]-med[:, None, :]).mean(axis=1)
            out[start:start+k, i] = mae[:, 1] - mae[:, 0]
    out[:, 3] = np.average(out[:, :3], weights=counts, axis=1)
    rows = []
    for i, g in enumerate([*GROUPS, "all"]):
        lo, median, hi = np.quantile(out[:, i], [.025, .5, .975])
        rows.append(dict(sample=name, held_out=g, n_boot=n, lo=lo, median=median, hi=hi))
    return rows


def stellar_mass_swap(x, g):
    """Isolate sensitivity to M while holding all fitted periods and m fixed."""
    a = prepare(x[x.in_gold])
    b = prepare(a.assign(host_msun=g.loc[a.source_id, "m1_msun"].to_numpy()))
    require(np.array_equal(a.source_id, b.source_id), "Source alignment failed")
    return pd.DataFrame(dict(source_id=a.source_id, days=a.days, mass_mj=a.mass_mj,
                             oo_host=a.host_msun, gold_host=b.host_msun,
                             mass_ratio=b.host_msun/a.host_msun, oo_group=a.group, gold_group=b.group,
                             oo_band=a.linear, gold_band=b.linear, oo_ratio=a.ratio, gold_ratio=b.ratio,
                             group_changed=a.group.ne(b.group),
                             centre_changed=a.linear.eq("centre") != b.linear.eq("centre")))


def weighted_median(x, w):
    idx = np.argsort(x)
    cumul = np.cumsum(w[idx])
    require(cumul[-1] > 0 and np.min(w) >= 0, "Invalid weights")
    return x[idx[np.searchsorted(cumul, .5*cumul[-1])]]


def simulated(t):
    """True-orbit projections through the recorded GJCC pilot. No catalogue corrections."""
    def widths(values, edges):
        return np.diff(np.log(edges))[np.searchsorted(edges, values, side="right") - 1]

    t = t.copy()
    base = widths(t.days, P_EDGES)*widths(t.mass_mj, M_EDGES)/t.n_geom
    # Original proposal cell areas, before applying the companion-mass cut.
    rows = []
    for j, model in enumerate(["period", "linear"]):
        bump = np.exp(-.5*(offsets(t)[:, j]/CENTRE)**2)
        for case, weight in [(model+"_only", base*bump), ("smooth_plus_"+model, base*(1+bump))]:
            t["weight"] = weight
            for stage in ["input"] + [k+"_"+a for k in NOISE for a in ["det", "p5"]]:
                y = t if stage == "input" else t[t[stage].eq(1)]
                for g in GROUPS:
                    x = y[y.host_bin == g]
                    w = x.weight.to_numpy()
                    per_host = x.groupby("source_id").weight.sum()
                    median = weighted_median(x.days.to_numpy(), w)
                    omits = []
                    for reg in t.region.unique():
                        keep = x.region.ne(reg).to_numpy()
                        omits.append(weighted_median(x.days.to_numpy()[keep], w[keep]))
                    rows.append(dict(scenario=case, stage=stage, group=g, draws=len(x),
                                     hosts=len(per_host), effective_hosts=w.sum()**2/(per_host**2).sum(),
                                     median_true_days=median, omit_min=min(omits), omit_max=max(omits),
                                     centre_fraction=np.average(x.linear.eq("centre"), weights=w),
                                     fixed_fraction=np.average(x.period.eq("centre"), weights=w)))
    return pd.DataFrame(rows)



def fine_counts(cat):
    """The original 0.6–1.4 domain at 0.1 solar-mass resolution plus out-of-range controls."""
    x = cat[cat.o_ok & cat.clean & cat.o_flag_bits.eq(0) & cat.d.le(500)
            & cat.om.ge(5) & cat.om.lt(20)].rename(columns={
                "M1": "host_msun", "d": "distance_pc", "om": "mass_mj", "o_P": "days"})
    a = prepare(x.reset_index())
    code = np.searchsorted(np.arange(6, 15)/10., a.host_msun, side="right")
    # Preserve the upper-inclusive primary domain if a host lies exactly at 1.4.
    code[a.host_msun.eq(1.4)] = 8
    rows = []
    rng = np.random.default_rng(1223)
    for i in sorted(np.unique(code)):
        g = a[code == i]
        label = {0: "below_0.6", 9: "above_1.4"}.get(i, f"{(i+5)/10:.1f}-{(i+6)/10:.1f}")
        if len(g) >= 5:
            lo, hi = np.quantile(bootstrap_medians(g, rng)[:, 0], [.025, .975])
        else:
            lo = hi = np.nan
        rows.append(dict(mass_range=label, in_domain=0 < i < 9, n=len(g),
                         inner=g.linear.eq("inner").sum(), centre=g.linear.eq("centre").sum(),
                         outer=g.linear.eq("outer").sum(), fixed_period=g.period.eq("centre").sum(),
                         median_host=g.host_msun.median(), median_days=g.days.median(),
                         days_lo=lo, days_hi=hi, snow_days=g.p_snow.median(),
                         median_ratio=g.ratio.median()))
    return pd.DataFrame(rows)


def outer_coverage(t):
    """Separate finite period support from loss of sensitivity inside that support."""
    p_snow = P0*np.sqrt(t.host_msun**3/(t.host_msun + t.mass_mj/MJ))
    observed_range = p_snow * 10**(.225*1.5) <= P_EDGES[-1]
    rows = []
    for group in GROUPS:
        for label, mask in [("all", np.ones(len(t), dtype=bool)), ("full_outer", observed_range),
                            ("limited", ~observed_range)]:
            x = t[t.host_bin.eq(group) & t.linear.eq("outer") & mask]
            if x.empty:
                continue
            for noise in NOISE:
                rows.append(dict(group=group, support=label, noise=noise, draws=len(x),
                                 stars=x.source_id.nunique(), detections=int(x[noise+"_det"].sum()),
                                 p5=int(x[noise+"_p5"].sum()), recovery=x[noise+"_p5"].mean()))
    return pd.DataFrame(rows)




def modal_locations(values, bandwidth, multiplicity=None):
    """Modes of densities per dex, returned in linear units. Fixed 0.001-dex grid."""
    # A Gaussian sum has its maximum within the range of the data.
    grid = np.arange(np.floor(1000*values.min())-1, np.ceil(1000*values.max())+2)/1000
    kernel = np.exp(-.5*((values[:, None]-grid[None, :])/bandwidth)**2)
    density = kernel.mean(axis=0)/(bandwidth*np.sqrt(2*np.pi))
    best = 10**grid[density.argmax()]
    boot = None
    if multiplicity is not None:
        boot = np.empty(len(multiplicity))
        for k in range(0, len(boot), 250):
            score = multiplicity[k:k+250] @ kernel
            boot[k:k+250] = 10**grid[score.argmax(axis=1)]
    return best, boot, grid, density


def peak_table(sample, d):
    rows, curves, contrasts = [], [], []
    rng = np.random.default_rng(122307)
    for width in [CENTRE, .04, .10]:
        locations, draws = {}, {}
        for g in GROUPS:
            v = d[d.group.eq(g)]
            n = len(v)
            counts = None
            if width == CENTRE and sample in (BASE, EXPANDED, "oo_outside_gold", "gold_5_20"):
                counts = rng.multinomial(
                    n, np.full(n, 1/n), size=N_PRED).astype(float)
            for field, values, h in [("period_days", np.log10(v.days.to_numpy()), 1.5*width),
                                     ("snow_days", np.log10(v.p_snow.to_numpy()), 1.5*width),
                                     ("a_over_snow", np.log10(v.ratio.to_numpy()), width)]:
                best, boot, _, _ = modal_locations(values, h, counts)
                low, high = np.quantile(boot, [.025, .975]) if boot is not None else (np.nan, np.nan)
                rows.append(dict(sample=sample, group=g, n=n, width_dex=width,
                                 quantity=field, mode=best, lo=low, hi=high))
                locations[g, field], draws[g, field] = best, boot
                if sample == BASE and width == CENTRE and field != "snow_days":
                    # Additional support beyond the data for plotting the density tails.
                    plot_grid = np.arange(2.4, 3.701, .003) if field == "period_days" else np.arange(-.5, .501, .003)
                    y = np.exp(-.5*((values[:, None]-plot_grid)/h)**2).mean(0)/(h*np.sqrt(2*np.pi))
                    curves.extend([dict(group=g, quantity=field, log10_value=x, density_per_dex=p)
                                   for x, p in zip(plot_grid, y)])
        for field in ("period_days", "snow_days", "a_over_snow"):
            lo, hi = np.nan, np.nan
            if draws["low", field] is not None:
                lo, hi = np.quantile(draws["high", field]/draws["low", field], [.025, .975])
            contrasts.append(dict(sample=sample, width_dex=width, quantity=field,
                                  high_over_low=locations["high", field]/locations["low", field],
                                  lo=lo, hi=hi))
    return rows, curves, contrasts



def compute(archive=DEFAULT_ARCHIVE):
    d, g = raw(archive)
    screened = select(d, g)
    summaries, extremes, permutations, errors, scores, intervals = [], [], [], [], [], []
    modes, curves, changes = [], [], []
    for sample, x, cuts in samples(screened, g):
        y = prepare(x, cuts)
        require(y.source_id.is_unique, "Non-unique host")
        a, b, c = peak_table(sample, y)
        modes.extend(a)
        curves.extend(b)
        changes.extend(c)
        r, v = summarize(sample, y, cuts)
        summaries.extend(r)
        extremes.extend(v)
        a, b = holdout(sample, y)
        errors.extend(a)
        scores.extend(b)
        if sample in (BASE, EXPANDED, "oo_outside_gold", "oo_10_20"):
            permutations.extend(permutation_test(sample, y))
        intervals.extend(uncertainty(sample, y))
        if sample == BASE:
            swap = stellar_mass_swap(y, g)
    t = pilot(HERE.parent/"recovery/pilot.csv.gz")
    rates = paired_table(t)
    rates = rates[rates["sample"].isin(GROUPS) & rates.model.eq("linear") &
                  rates.metric.eq("p5") & rates.b.eq("outer")]
    return {"modes": pd.DataFrame(modes), "mode_ratios": pd.DataFrame(changes),
            "mode_curves": pd.DataFrame(curves), "host_bins": pd.DataFrame(summaries), "high_low": pd.DataFrame(extremes),
            "period_shuffle": pd.DataFrame(permutations), "forecast": pd.DataFrame(errors),
            "forecast_bootstrap": pd.DataFrame(intervals), "density": pd.DataFrame(scores),
            "stellar_mass_swap": swap, "pilot_rates": rates.reset_index(drop=True),
            "pilot_models": simulated(t), "fine_bins": fine_counts(d), "outer_coverage": outer_coverage(t)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    ap.add_argument("--out", type=Path, help="Write reference tables to a new folder")
    args = ap.parse_args()
    if args.out and args.out.exists():
        ap.error("Choose a fresh folder")
    data = compute(args.archive)
    if args.out:
        args.out.mkdir(parents=True)
    for key, frame in data.items():
        if args.out:
            frame.to_csv(args.out/(key+".tsv"), sep="\t", index=False, float_format="%.15g")
        else:
            ref = pd.read_csv(HERE/"results"/(key+".tsv"), sep="\t")
            pd.testing.assert_frame_equal(ref, frame, check_dtype=False, rtol=1e-11, atol=1e-11)
            if "source_id" in ref:
                np.testing.assert_array_equal(ref.source_id, frame.source_id)
        print("Wrote" if args.out else "Verified", key, len(frame), "rows")


if __name__ == "__main__":
    main()
