"""Run the observational epsilon Indi analysis after download.py. See RESULTS.md."""
import argparse
import json
from pathlib import Path
import platform

import fitz
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq

from indi_data import IDS, read_gaia, replay, sha, supplemental, visits
from indi_model import Model, physical, relative, RADIAL_RATE

# Conservative round upper scale: G * (1 Msun) / (1459 au)^2 at 275 mas.
WIDE_MAX = 4*np.pi**2*275/1459**2


def profile(model, fit, grid):
    def delta(q):
        r = model.fit(fit.p, fixed_q=q).white
        return float(r@r - fit.white@fit.white)
    q = fit.p[3]
    limits = [brentq(lambda x: delta(x) - 1, *sorted([q, endpoint]))
              for endpoint in (grid[0], grid[-1])]
    return pd.DataFrame({"q": grid, "delta_chi2": [delta(x) for x in grid]}), limits


def groups(year):
    """Visits separated by no more than seven days share a residual sign."""
    return np.cumsum(np.r_[True, np.diff(year)*365.25 > 7]) - 1


def bootstrap(m, fit, count, seed):
    g = groups(m.g.year.to_numpy())
    n = groups(m.n.year.to_numpy()) + g.max() + 1
    block = np.r_[g, n, n]
    rng = np.random.default_rng(seed)
    signal = m.predict(fit.p)
    samples = []
    for _ in range(count):
        signs = rng.choice([-1, 1], int(block.max()) + 1)
        f = m.fit(fit.p, data=signal + fit.residual * signs[block])
        samples.append(physical(f.p))
    draws = pd.DataFrame(samples)
    stats = draws.quantile([.16, .5, .84]).T
    stats.columns = ["p16", "p50", "p84"]
    return dict(replicates=count, seed=seed, gaia_blocks=len(set(g)),
                naco_blocks=len(set(n)), quantiles=stats.to_dict("index"))


def cases(gaia, multi, naco, main):
    def evaluate(name, g=gaia, n=naco, **kwargs):
        m = Model(g, n, **kwargs)
        f = m.fit(main.p) if len(n) else m.fit()
        row = dict(case=name, gaia_rows=len(g), naco_epochs=len(n), **f.summary())
        if m.free:
            row.update(acc_e=f.p[-2], acc_n=f.p[-1])
        return row

    results = [evaluate("joint"), evaluate("gaia_only", n=naco.iloc[:0]),
               evaluate("paired_only", g=gaia[gaia.paired]), evaluate("include_multipeak", g=multi),
               evaluate("common_0", common=0.), evaluate("common_1", common=1.),
               evaluate("no_perspective", perspective=False), evaluate("free_acc", free_acc=True)]
    for label, axis in zip(("east", "west", "north", "south"), [(1,0), (-1,0), (0,1), (0,-1)]):
        results.append(evaluate("wide_" + label, acceleration=np.array(axis)*WIDE_MAX))
    for season in sorted(gaia.season.unique()):
        results.append(evaluate(f"omit_{season}", g=gaia[gaia.season != season]))
    return pd.DataFrame(results)


def run(folder, out, offline, count, seed):
    out.mkdir(parents=True, exist_ok=True)
    ccd = read_gaia(folder)
    naco, cat, sources = supplemental(folder, offline)
    for f in ["paired.csv", "scan_profile.csv"] + [f"{kind}_{sid}.csv" for kind in ("epoch", "ccd")
                                                   for sid in IDS.values()]:
        sources[f] = {"sha256": sha(folder / f)}
    pairs, raw_profile = replay(folder, ccd)
    pair_log = pairs[["transit_a", "transit_b", "blend", "multi", "agis", "used_a", "used_b"]].copy()
    pair_log["same_id"] = pair_log.transit_a == pair_log.transit_b
    pair_log["selected"] = pair_log.agis & ~pair_log.blend & ~pair_log.multi
    pair_log.to_csv(out / "pair_audit.csv", index=False)
    raw_profile["delta"] = raw_profile.score - raw_profile.groupby(["sample", "acceleration"]).score.transform("min")
    minima = raw_profile.loc[raw_profile.groupby(["sample", "acceleration"]).score.idxmin()]
    minima.drop(columns=["delta"]).to_csv(out / "original_diagnostic.csv", index=False)
    g, multi = visits(ccd), visits(ccd, single=False)
    model = Model(g, naco)
    best = model.fit()
    checks = cases(g, multi, naco, best)
    checks.to_csv(out / "sensitivity.csv", index=False)
    prof, limits = profile(model, best, np.linspace(.735, .85, 116))
    prof.to_csv(out / "profile.csv", index=False)
    boot = bootstrap(model, best, count, seed)
    info = {"ids": IDS, "sources": sources, "runtime": dict(python=platform.python_version(),
            numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__, pymupdf=fitz.VersionBind),
            "selection": {"raw_pairs": len(pairs), "blended_pairs": int(pairs.blend.sum()),
                          "multipeak_pairs": int(pairs.multi.sum()), "same_id_pairs": int((pairs.transit_a == pairs.transit_b).sum()),
                          "agis_pairs": int(pairs.agis.sum()), "single_pairs": int(g.paired.sum()/2),
                          "visits": g.host.value_counts().to_dict(), "year_range": [g.year.min(), g.year.max()],
                          "AF_gates": sorted(set(int(x) for x in ccd.gate)), "selected_CCDs": g.groupby("host").n.sum().to_dict()},
            "model": dict(common_mas=.5, radial_rate_per_yr=RADIAL_RATE, wide_max_mas_yr2=WIDE_MAX),
            "joint": best.summary(), "joint_vector": best.p.tolist(), "q_delta_chi2_1": limits,
            "wild_bootstrap": boot, "catalog_comparison": {k: float(cat[k]) for k in
              ["mass_ratio", "mass_ratio_error", "period", "parallax", "rv_used_in_astrometry", "gof"]}}
    # Direct check against the *unfitted* NACO vectors using a Gaia-only local solution.
    only = Model(g, naco.iloc[:0]).fit()
    x, y = relative(only.p, naco.year.to_numpy())
    obs = np.stack([np.sin(np.deg2rad(naco.pa)), np.cos(np.deg2rad(naco.pa))]) * (naco.rho.to_numpy()*1000)
    info["gaia_extrapolation_rms_mas"] = {
        name: float(np.sqrt(np.mean(np.sum((obs - sign*np.array([x, y]))**2, axis=0))))
        for sign, name in [(1, "Bb_minus_Ba"), (-1, "reversed")]}
    residuals = multi[["host", "transit", "year", "pa", "paired", "multipeak", "sig", "n"]].copy()
    validation = Model(multi, naco)
    residuals["residual_mas"] = (validation.y - validation.predict(best.p))[:len(multi)]
    info["rms_mas"] = {f"{host}_{'excluded_multi' if flag else 'single'}":
                       float(np.sqrt(np.mean(d.residual_mas**2)))
                       for (host, flag), d in residuals.groupby(["host", "multipeak"])}
    residuals.to_csv(out / "residuals.csv", index=False)
    (out / "summary.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    print(checks[["case", "q", "parallax", "period", "chi2_red"]].round(6).to_string(index=False))
    print("Profile limits", limits, "Bootstrap", boot["quantiles"]["q"])
    return best, raw_profile, checks, prof, residuals, naco, info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path("observed"))
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument("--offline", action="store_true")
    p.add_argument("--seed", type=int, default=1223)
    p.add_argument("--bootstrap", type=int, default=1000)
    p.add_argument("--plot", action="store_true")
    args = p.parse_args()
    if args.bootstrap < 1:
        p.error("Need at least one bootstrap draw")
    result = run(args.data, args.out, args.offline, args.bootstrap, args.seed)
    if args.plot:
        from plot_indi import plot
        plot(args.out, *result)
