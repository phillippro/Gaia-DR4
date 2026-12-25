"""Test Gaia-only predictions against Hipparcos using the calibrated HGCA baseline."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from audit import INPUT, OUTPUT, GROUPS, require, write
from baseline_inputs import BASE, saved, RAD
from baseline_native import COLUMNS, WIDE, REFINED, reference
from orbit_integrals import PARTS, jacobians, output_name, systematic, SUMMARY
from peaks import multiple_modes
from physical import data_frames, load_draws
from volume_nss import scaling
from wide_orbits import wide, radius

# Diagnostic variants. Units for the added uncertainty are mas/yr on the DR4 to Hip baseline.
MODES = ("dr4", "joint", "formal", "broad", "instant", "velocity")
FLOOR = dict(dr4=0.05, joint=0.05, formal=0.0, broad=0.10, instant=0.05, velocity=0.05)


def correction(h):
    """First-order change of angular velocity components over 1.5 yr."""
    rv = 0.0 if not np.isfinite(h.radial_velocity) else h.radial_velocity
    u = rv * h.parallax_gaia / 4.740470446
    a, d = h.pmra_gaia, h.pmdec_gaia
    k = a * np.tan(np.deg2rad(h.gaia_dec))
    delta = 1.5 * np.array([-2.0 * u * a + k * d, -2.0 * u * d - k * a]) / (1000.0 * RAD)
    t = 2017.5 - np.array([h.epoch_ra_gaia, h.epoch_dec_gaia])
    return delta * (1.0 - t / reference(h)[1])


def quantiles(x, w, order=None):
    order = np.argsort(x) if order is None else order
    cdf = np.cumsum(w[order])
    return x[order[np.searchsorted(cdf, np.array([0.16, 0.5, 0.84]) * cdf[-1])]]


def chisq(r, C):
    return np.sum(r * (r @ np.linalg.inv(C)), axis=-1)


def projection(d, sid):
    return np.vstack([d[str(sid) + "_" + str(j)].astype(float) for j in range(PARTS)])


def weights(sample, stat, host):
    part = np.repeat(np.arange(PARTS), [int(stat["run" + str(j) + "_saved"]) for j in range(PARTS)])
    origin = np.array([stat["run" + str(j) + "_origin"] for j in range(PARTS)])
    require(len(sample) == len(part), "Lost draws")
    m, j, _ = jacobians(sample[:, 2], host)
    logw = sample[:, 3] + origin[part] - origin.max()
    with np.errstate(divide="ignore"):
        logw += np.log(j)
    require(np.isfinite(logw).any(), "All draws outside physical domain")
    return part, m, logw - logsumexp(logw)


def one(d, h, stat, case, rep, seed):
    sid = int(h.name)
    host = h[case]
    part, m, logw = weights(d, stat, host)
    p = d[:, 0]
    au = radius(p, host, m)
    inside = (m >= 5.0) & (m < 20.0)
    outer = wide(au) & inside
    fields = {"period": p, "mass": m, "au": au, "ecc": d[:, 1]}
    orders = {k: np.argsort(t) for k, t in fields.items()}
    cov = reference(h)[2]
    add = correction(h)
    extra = np.array([[stat.var_east, stat["cov"]], [stat["cov"], stat.var_north]])
    miss = np.array([stat.single_east, stat.single_north])
    keys = dict(
        case=case,
        source_id=sid,
        hip_id=h.hip_id,
        host=host,
        standard_hip=h.format_solution == 5,
        best_days=stat.best_days,
    )
    rng = np.random.default_rng([2026122480, seed, sid])
    u = (np.arange(rep) + rng.random(rep)) / rep
    rng.shuffle(u)
    idx = orders["period"]
    out = []
    draws = {}
    for label in MODES:
        C = cov + np.eye(2) * FLOOR[label] ** 2
        bias = add if label == "velocity" else np.zeros(2)
        raw = d[:, 6:8] if label == "instant" else d[:, 4:6]
        score = chisq(raw + bias, C)
        lbase = -0.5 * chisq(miss + bias, C + extra) - 0.5 * np.linalg.slogdet(C + extra)[1]
        complete = logw - 0.5 * score
        gain = logsumexp(complete) - 0.5 * np.linalg.slogdet(C)[1] - lbase
        stable = logw if label == "dr4" else complete
        w = np.exp(stable - logsumexp(stable))
        support = 1.0 / (w @ w)
        r = dict(
            **keys,
            variant=label,
            extra_error=FLOOR[label],
            single_q=chisq(miss + bias, C + extra),
            log_gain=gain,
            ess=support,
            maximum=w.max(),
            p_in=inside @ w,
            p_wide=outer @ w,
            p5=(abs(p / stat.best_days - 1.0) <= 0.05) @ w,
            average_q=score @ w,
            tail_average=np.exp(-0.5 * score) @ w
        )
        for k, t in fields.items():
            r[k + "_lo"], r[k], r[k + "_hi"] = quantiles(t, w, orders[k])
        for j in range(PARTS):
            mask = part == j
            wi = np.exp(stable[mask] - logsumexp(stable[mask]))
            key = "run" + str(j)
            r[key + "_ess"] = 1.0 / (wi @ wi)
            r[key + "_wide"] = outer[mask] @ wi
            r[key + "_period"] = quantiles(p[mask], wi)[1]
            r[key + "_log_gain"] = (
                logsumexp(complete[mask])
                - logsumexp(logw[mask])
                - 0.5 * np.linalg.slogdet(C)[1]
                - lbase
            )
        r["run_discrepancy"] = abs(r["run0_log_gain"] - r["run1_log_gain"])
        r["max_run_shift"] = abs(np.log(r["run0_period"] / r["run1_period"]))
        r["numerical_flag"] = (
            min(r["run0_ess"], r["run1_ess"]) < 100.0
            or r["maximum"] > 0.05
            or r["run_discrepancy"] > 0.20
            or r["max_run_shift"] > 0.05
        )
        cdf = np.cumsum(w[idx])
        draws[label] = p[idx[np.searchsorted(cdf, u * cdf[-1])]]
        out.append(r)
    return out, draws


def unchanged(d, case, rep, seed):
    # Use the full astrometric analysis with its refinements for hosts without a Hip match.
    raw, k = load_draws(case, d)
    with np.load(output_name(INPUT) / "refinement.npz", allow_pickle=False) as z:
        mask = z["design"] == case
        ref = pd.Index(d.source_id).get_indexer(z["source_id"][mask])
        require((ref >= 0).all(), "Missing refined source")
        raw[ref] = z["draws"][mask]
        k["dark_log"][ref] = z["metrics"][mask][:, :, SUMMARY.index("dark_log")]
    rng = np.random.default_rng(seed)
    output = np.empty((len(d), rep))
    for i, (samples, logz) in enumerate(zip(raw, k["dark_log"])):
        w = np.exp(logz - logsumexp(logz))
        ix = systematic(w, rep, rng)
        rng.shuffle(ix)
        output[i] = samples[ix, 0, rng.integers(samples.shape[-1], size=rep)]
    return output


def trends(stars, d, case, rep, seed):
    first = unchanged(d, case, rep, seed)
    keys = pd.Index(d.source_id)
    rng = np.random.default_rng([seed, 100])
    masks = {k: np.flatnonzero(d.group.eq(k)) for k in GROUPS}
    resample = {k: rng.choice(j, (rep, len(j))) for k, j in masks.items()}
    rows = []
    for k in MODES:
        a = first.copy()
        for sid, by_law in stars.items():
            a[keys.get_loc(sid)] = by_law[k]
        row = dict(case=case, variant=k, stars=len(d), matched=len(stars), replicates=rep)
        delta = {}
        for group, index in resample.items():
            x = a[index, np.arange(rep)[:, None]]
            values = multiple_modes(x)
            row[group + "_lo"], row[group], row[group + "_hi"] = np.quantile(
                values, [0.025, 0.5, 0.975]
            )
            delta[group] = values
        ratio = delta["high"] / delta["low"]
        if k == "dr4":
            before = ratio.copy()
        row["ratio_lo"], row["ratio"], row["ratio_hi"] = np.quantile(ratio, [0.025, 0.5, 0.975])
        row["diff_lo"], row["diff"], row["diff_hi"] = np.quantile(
            ratio - before, [0.025, 0.5, 0.975]
        )
        rows.append(row)
    return rows


def run(folder, dest, rep):
    h, scans = saved(folder)
    meta = pd.read_csv(
        folder / "calculation.tsv", sep="\t", float_precision="round_trip", index_col="source_id"
    )
    np.testing.assert_array_equal(h.hip_id, meta.hip_id.loc[h.index])
    first = []
    result = []
    shift = []
    omission = []
    diag = []
    draws = {case: {} for case in ("target", "survey")}
    second = pd.read_csv(
        folder / "refined_calculation.tsv",
        sep="\t",
        float_precision="round_trip",
        index_col="source_id",
    )
    require(
        set(second.index) == set(REFINED) and second.proposals.eq(131072).all(),
        "Wrong refined cohort",
    )
    with np.load(folder / "projection.npz", allow_pickle=False) as z, np.load(
        folder / "refined_projection.npz", allow_pickle=False
    ) as fine:
        np.testing.assert_array_equal(z["columns"], np.array(COLUMNS))
        for sid, row in h.iterrows():
            s = meta.loc[sid]
            a = projection(z, sid)
            if sid in REFINED:
                for j, case in enumerate(draws):
                    if np.isfinite(row[case]):
                        first += one(a, row, s, case, rep, j)[0]
                np.testing.assert_allclose(s.best_q, second.loc[sid].best_q, rtol=1.0e-9)
                s = second.loc[sid]
                a = projection(fine, sid)
            pos, L, C = reference(row)
            cov = C + np.eye(2) * 0.05 ** 2
            q = chisq(np.array([s.best_east, s.best_north]), cov)
            np.testing.assert_allclose(q, s.best_q, rtol=1.0e-9)
            v = correction(row)
            diag.append(
                dict(
                    source_id=sid,
                    hip_id=row.hip_id,
                    target=np.isfinite(row.target),
                    survey=np.isfinite(row.survey),
                    sep_mas=row.sep_arcsec * 1000.0,
                    baseline_ra=L[0],
                    baseline_dec=L[1],
                    var_e=C[0, 0],
                    var_n=C[1, 1],
                    cov=C[0, 1],
                    standard=row.format_solution == 5,
                    ref_ra_mas=(row.ra0 - row.ra) * 3600000.0,
                    ref_dec_mas=(row.dec0 - row.dec) * 3600000.0,
                    frame_change=np.linalg.norm(v),
                    best_q=s.best_q,
                    single_q=s.single_q,
                    hgca_chisq=row.chisq,
                    gaia_p=s.best_days,
                )
            )
            for j, case in enumerate(draws):
                if not np.isfinite(row[case]):
                    continue
                records, series = one(a, row, s, case, rep, j)
                result.extend(records)
                draws[case][sid] = series
    a = pd.DataFrame(result)
    f = pd.DataFrame(diag)
    write(f, "baseline_coverage", dest)
    write(a, "baseline_stars", dest)
    old = pd.DataFrame(first)
    require(
        set(old[old.numerical_flag & old.variant.eq("joint")].source_id) == set(REFINED),
        "Incorrect first-run numerical flags",
    )
    write(old, "baseline_initial", dest)
    table = []
    for (case, label), z in a.groupby(["case", "variant"]):
        table.append(
            dict(
                case=case,
                variant=label,
                n=len(z),
                stable=(~z.numerical_flag).sum(),
                wide_expected=z.p_wide.sum(),
                better=(z.log_gain > 0.0).sum(),
                median_gain=z.log_gain.median(),
                median_eff=z.ess.median(),
                min_eff=z.ess.min(),
                above_50pct=z.p_wide.gt(0.5).sum(),
                large_residual=z.tail_average.lt(0.01).sum(),
                max_gap=z.run_discrepancy.max(),
            )
        )
    write(table, "baseline_scores", dest)
    print(f[["best_q", "single_q", "frame_change"]].describe().round(4), flush=True)
    print(
        a.loc[
            a.source_id.eq(WIDE),
            [
                "variant",
                "period_lo",
                "period",
                "period_hi",
                "au",
                "mass",
                "p_wide",
                "log_gain",
                "ess",
                "run_discrepancy",
                "numerical_flag",
            ],
        ]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    for j, (case, w) in enumerate(draws.items()):
        d = data_frames(case)[0]
        outside = d[~d.source_id.isin(h.index)]
        r = scaling(outside, case, np.random.default_rng(2612245 + j), rep)
        r["omitted"] = len(d) - len(outside)
        omission.append(r)
        shift += trends(w, d, case, rep, 26122470 + j)
    write(shift, "baseline_scaling", dest)
    write(omission, "baseline_omission", dest)
    print(
        pd.DataFrame(shift)[["case", "variant", "ratio", "ratio_lo", "ratio_hi", "diff"]].round(4),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=BASE)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    args = p.parse_args()
    run(args.folder, args.out, args.rep)
