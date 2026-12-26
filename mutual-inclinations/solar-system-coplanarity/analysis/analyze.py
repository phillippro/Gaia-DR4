"""Run the Solar System benchmark and the two disjoint population comparisons."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from geometry import benchmark
from inference import Model, contrast, fit, quantiles
from inputs import HERE, ROOT, pairs, transits

RESONANT = {"GJ876", "HD82943", "HD128311", "HD37124"}
FAMILIES = ["Gaussian", "Fisher", "Rayleigh", "Mixture", "Cold"]
CUTS = (1.25, 2.0, 5.0, 10.0, 15.0)


def primary_pairs():
    data = pd.read_csv(ROOT / "giant_pairs.csv")
    d = data[(data.host != "GJ876") | data.pair.isin(["b-c", "host"])]
    if d.duplicated(["host", "study"]).any() or d.host.nunique() != 44:
        raise ValueError("Expected one selected pair per study and host, 44 hosts")
    return d.reset_index(drop=True)


def select(d, order):
    ranked = d.assign(rank=d.study.map(order.index)).sort_values("rank")
    return ranked.drop_duplicates("host").sort_values("host")


def cases(d, errors, baseline_only):
    u = select(d, "KHL")
    yield "KHL", u, "flat"
    if baseline_only:
        return
    yield "KHL", u, "log"
    yield "KHL_no876", u[u.host != "GJ876"], "flat"
    yield "KHL_nores", u[~u.host.isin(RESONANT)], "flat"
    yield "KHL_audit", u[errors[u.index] <= 0.03], "flat"
    for order in ["HLK", "LKH"]:
        yield order, select(d, order), "flat"


def selection_stress(models, curves, x, borders):
    """Conditional-on-detection experiment. These efficiencies are hypothetical."""
    rows = []
    for ratio in (0.25, 0.5, 1.0, 2.0, 4.0):
        efficiency = (1 + (ratio - 1) * np.exp(-0.5 * (x / 5.0) ** 2)) / max(1.0, ratio)
        fits = {}
        for m in models:
            basis, acceptance = m.basis(borders, curves, efficiency)
            fits[m.name] = m.evaluate(basis, "flat", acceptance)
        _, ref, ref_loo = fits["Gaussian"]
        for name, (intervals, info, loo) in fits.items():
            delta, se = contrast(loo, ref_loo)
            rows.append(
                dict(
                    ratio=ratio,
                    model=name,
                    n=len(curves),
                    dlnZ_Gaussian=info["logZ"] - ref["logZ"],
                    dLOO_Gaussian=delta,
                    se_Gaussian=se,
                    **intervals[0],
                )
            )
    return pd.DataFrame(rows)


def giants(d, n=140, order=26, baseline_only=False):
    x, borders, _, _ = pairs.normal_grid(n)
    edges = np.geomspace(0.1, 60, n + 1)
    models = [Model(name, edges, CUTS, order) for name in FAMILIES]
    summaries, fractions, hosts = [], [], []
    tables = {}
    for tail in ["normal"] if baseline_only else ["normal", "t4"]:
        print(f"Reconstructing {len(d)} host-study likelihoods ({tail})", flush=True)
        curves, errors = zip(*(pairs.reconstruct(r, x, borders, tail) for r in d.itertuples()))
        curves, errors = np.array(curves), np.array(errors)
        bases = {m.name: m.basis(borders, curves) for m in models}
        for sample, u, prior in cases(d, errors, baseline_only):
            meta = dict(sample=sample, tail=tail, prior=prior, n=len(u))
            fits = {m.name: m.evaluate(bases[m.name][u.index], prior) for m in models}
            for name, (intervals, info, loo) in fits.items():
                header = dict(**meta, model=name)
                row = dict(**header, kl_nats=info["kl_nats"], grid_ess=info["grid_ess"])
                for ref in ("Gaussian", "Rayleigh", "Fisher"):
                    _, ref_info, ref_loo = fits[ref]
                    row[f"dlnZ_{ref}"] = info["logZ"] - ref_info["logZ"]
                    row[f"dLOO_{ref}"], row[f"se_{ref}"] = contrast(loo, ref_loo)
                row.update({k: v for k, v in info.items() if k.startswith("cold")})
                summaries.append(row)
                fractions.extend(dict(**header, **iv) for iv in intervals)
            for j, r in enumerate(u.itertuples()):
                row = dict(
                    **meta,
                    host=r.host,
                    source=r.study,
                    pair=r.pair,
                    max_cdf_error=errors[r.Index],
                )
                # Common, unknown per-host likelihood constants cancel in differences.
                for name in FAMILIES[1:]:
                    row[name + "_v_Gaussian"] = fits[name][2][j] - fits["Gaussian"][2][j]
                hosts.append(row)
        if tail == "normal" and not baseline_only:
            print("Evaluating five hypothetical selection curves", flush=True)
            selected = curves[select(d, "KHL").index]
            tables["selection"] = selection_stress(models, selected, x, borders)
    tables.update(
        models=pd.DataFrame(summaries),
        thresholds=pd.DataFrame(fractions),
        held_out=pd.DataFrame(hosts),
    )
    return tables


def transit_cases(d):
    yield "strict", d, "transit_multi", 5, "log"
    yield "compact", d, "multi", 5, "log"
    yield "M_only", d[d.source == "M"], "transit_multi", 5, "log"
    yield "flat_width", d, "transit_multi", 5, "flat"
    for sd in (2, 10, 15):
        yield f"D_error_{sd}", d, "transit_multi", sd, "log"


def projected(d, reference_angle):
    """Compare common and independent widths for single and multiple transits."""
    grid = transits.GRID
    use = (grid >= np.log(0.5)) & (grid <= np.log(60.0))
    s = np.exp(grid[use])
    rows, comparisons = [], []
    for case, sub, flag, sd, prior in transit_cases(d):
        log_prior = np.log(s) if prior == "flat" else np.zeros(len(s))
        ll = transits.matrix(sub, sd=sd)[:, use]
        split = sub[flag].to_numpy(dtype=bool)
        if not split.any() or split.all():
            raise ValueError("Both transit groups are required")
        meta = dict(case=case, prior=prior, D_error_deg=sd if "D" in set(sub.source) else None)
        results = {}
        loo_split = np.empty(len(sub))
        for group, mask in [
            ("pooled", np.ones(len(sub), bool)),
            ("single", ~split),
            ("multi", split),
        ]:
            p, info, loo = fit(log_prior, lambda: iter(ll[mask]))
            results[group] = (p, info["logZ"], loo)
            if group != "pooled":
                loo_split[mask] = loo
            lo, mid, hi = quantiles(s, p)
            fraction = pairs.cdf("Fisher", reference_angle, s)
            f_lo, f_mid, f_hi = quantiles(fraction, p)
            rows.append(
                dict(
                    **meta,
                    group=group,
                    n=mask.sum(),
                    width025=lo,
                    width50=mid,
                    width975=hi,
                    cut_deg=reference_angle,
                    F025=f_lo,
                    F50=f_mid,
                    F975=f_hi,
                    kl_nats=info["kl_nats"],
                    grid_ess=info["grid_ess"],
                )
            )
        p1, z1, _ = results["single"]
        pm, zm, _ = results["multi"]
        _, z0, loo0 = results["pooled"]
        delta, se = contrast(loo_split, loo0)
        comparisons.append(
            dict(
                **meta,
                n_single=(~split).sum(),
                n_multi=split.sum(),
                dlnZ_split=z1 + zm - z0,
                dLOO_split=delta,
                se=se,
                p_multi_narrower=pm @ (1 - np.cumsum(p1) + p1 / 2),
            )
        )
    return {"projected": pd.DataFrame(rows), "multiplicity": pd.DataFrame(comparisons)}


def run(out, n=140, order=26, baseline_only=False):
    if n < 20 or order < 2:
        raise ValueError("Use at least 20 width cells and two mixture nodes")
    solar = benchmark()
    pairs_data = primary_pairs()
    angles = pd.read_csv(ROOT / "constraints.csv")
    angles = angles[angles.source.isin(["M", "D"])]
    if len(angles) != 28 or not angles.host.is_unique:
        raise ValueError("Expected 28 unique DR4-based angular summaries")
    common = sorted(set(angles.host) & set(pairs_data.host))
    print(f"Exact-name matches across the two samples: {common}", flush=True)
    tables = {"geometry": solar}
    tables.update(giants(pairs_data, n, order, baseline_only))
    if not baseline_only:
        cut = float(solar.set_index("pair").at["EMB-Jupiter", "angle_deg"])
        tables.update(projected(angles, cut))
    out.mkdir(exist_ok=True, parents=True)
    for name, df in tables.items():
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.10g")
    print(tables["models"].head(5).round(3).to_string(index=False))
    if "multiplicity" in tables:
        print(tables["multiplicity"].round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "results")
    parser.add_argument("--widths", type=int, default=140)
    parser.add_argument("--nodes", type=int, default=26)
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    if (args.widths, args.nodes, args.baseline_only) != (140, 26, False):
        if args.out.resolve() == (HERE / "results").resolve():
            parser.error("Use --out with a different directory for a nonstandard run")
    run(args.out, args.widths, args.nodes, args.baseline_only)
