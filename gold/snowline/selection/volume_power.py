"""Forward test with a counted parent population, stratified cadence sample and native warning masks."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, OUTPUT, band, calibration, write, require
from guard import perturbed
from model import NBIN, PERIOD_EDGES, NULL_LAWS, SIGNALS, STRESS, LAW, Response, draw_surveys
from native import MJ
from peaks import multiple_modes, single
from power import Search, critical, evaluate, divide, quantile95, KEYS
from volume import VOLUME, sample
from volume_catalogue import sample_frame, observed

KEYS_PAIR = ["star", "block", "trial", "noise"]
EXPTS = (
    ("survey", "synthetic", False, "block"),
    ("survey_residual", "residual", False, "block"),
    ("survey_distance", "synthetic", True, "block"),
    ("survey_sky_a", "synthetic", False, "sky0"),
    ("survey_sky_b", "synthetic", False, "sky1"),
)


def trials(folder=VOLUME, profile="field"):
    r = pd.read_parquet(folder / (profile + ".parquet"))
    h = sample(folder)
    x = r.merge(
        h[["source_id", "star", "host_msun", "group", "stratum", "sky", "half", "near", "weight"]],
        on="star",
        validate="many_to_one",
        how="left",
    )
    require(
        x.source_id.notna().all() and x.source_id.nunique() == len(h),
        "Incomplete survey simulation",
    )
    x["donor_id"] = x.source_id
    n = len(h)
    require(
        x.admitted.eq(x.bits.ge(0)).all() and x.solution.notna().equals(x.admitted),
        "Bad warning mask",
    )
    require(not x.duplicated(KEYS_PAIR + ["injected"]).any(), "Duplicate paired trial")
    pos = x.injected
    require(np.array_equal(x.loc[pos, KEYS_PAIR], x.loc[~pos, KEYS_PAIR]), "Mismatched surveys")
    require(
        set(x.noise) == {"synthetic", "residual"}
        and x.block.min() == 0
        and x.block.max() + 1 == x.block.nunique(),
        "Incomplete survey blocks",
    )
    for field in ("true_mj", "true_days", "true_e"):
        require(
            np.array_equal(
                x.loc[pos & x.noise.eq("synthetic"), field],
                x.loc[pos & x.noise.eq("residual"), field],
            ),
            "Noise cases changed true orbit",
        )
    require(
        len(x) == n * x.block.nunique() * (64 if profile == "field" else 48),
        "Missing survey injections",
    )
    logarea = np.log(80.0) * (np.log(25.0) if profile == "field" else 1.0)
    require(
        np.allclose(x[pos].groupby(["star", "block", "noise"]).area.sum(), logarea),
        "Incorrect sampling areas",
    )
    calibration(x)
    x["selected"] = x.bits.eq(0) & x.fit_mj.ge(5) & x.fit_mj.lt(20)
    z = x[pos].copy()
    z["control"] = x.loc[~pos, "selected"].to_numpy()
    z["mass_stratum"] = z.stratum // 4
    z["fit_band"] = band(z.period_days, z.host_msun, z.fit_mj)
    z["true_band"] = band(z.true_days, z.host_msun, z.true_mj)
    z["err"] = abs(z.period_days / z.true_days - 1.0)
    z["area"] = z.area * z.weight
    return z.drop(columns=["solution"])


def exposure(x, obs, tag):
    rows = []
    for noise, q in x.groupby("noise"):
        for g in GROUPS:
            a = q[q.group == g].copy()
            if tag == "planets":
                a = a[a.true_mj.ge(5) & a.true_mj.lt(20)]
            for b in ("all", "inner", "centre", "outer") if tag == "planets" else ("all",):
                s = a if b == "all" else a[a.true_band == b]
                w = s.area.to_numpy()
                p = s.selected.to_numpy()
                k = s.control.to_numpy()
                v = obs[(obs.group == g) & obs.eligible]
                s_count = v.selected.sum()
                row = dict(
                    companion=tag,
                    noise=noise,
                    group=g,
                    band=b,
                    trial_hosts=s.star.nunique(),
                    exposures=len(v),
                    observed=s_count,
                    observed_fraction=s_count / len(v),
                    trials=len(s),
                    accepted=s.admitted.sum(),
                    zero=s.bits.eq(0).sum(),
                    selected=p.sum(),
                    negative=k.sum(),
                    correct_P=(s.selected & s.err.le(0.05)).sum(),
                    effective=w.sum() ** 2 / (w @ w),
                )
                for field, ok in [
                    ("p_admitted", s.admitted),
                    ("p_selected", p),
                    ("p_negative", k),
                    ("p_correct_P", s.selected & s.err.le(0.05)),
                    ("p_same_band", s.selected & s.fit_band.eq(s.true_band)),
                ]:
                    row[field] = np.average(ok, weights=w)
                row["gain"] = row["p_selected"] - row["p_negative"]
                rows.append(row)
    return rows


def paired(x, rep=4096):
    """Bootstrap sampled stars within the 12 parent cells. Avoid trial-level pseudo-replication."""
    out = []
    d = x[x.true_mj.ge(5) & x.true_mj.lt(20)]
    for (noise, g), a in d.groupby(["noise", "group"]):
        R = np.random.default_rng([201022, 0 if noise == "synthetic" else 1, GROUPS.index(g)])
        s = a[
            ["star", "stratum", "area", "true_band", "selected", "err", "fit_band", "control"]
        ].copy()
        metrics = ["den", "sel", "p5", "same", "ctrl"]
        code = ["centre", "outer"]
        v = []
        for name in code:
            weights = s.area * s.true_band.eq(name)
            for item, y in zip(
                metrics,
                [
                    1,
                    s.selected,
                    s.selected & s.err.le(0.05),
                    s.selected & s.fit_band.eq(s.true_band),
                    s.control,
                ],
            ):
                k = name + "_" + item
                s[k] = weights * y
                v.append(k)
        tab = s.groupby(["stratum", "star"])[v].sum()
        total = np.zeros((rep + 1, len(v)))
        for z, t in tab.groupby(level=0):
            n = len(t)
            total[0] += t.sum().values
            total[1:] += R.multinomial(n, np.full(n, 1.0 / n), size=rep) @ t.to_numpy()
        t = total.reshape(len(total), 2, len(metrics))
        t = t / t[:, :, 0, None]
        for k, name in enumerate(metrics[1:], 1):
            vals = np.column_stack([t[:, 0, k], t[:, 1, k], t[:, 0, k] - t[:, 1, k]])
            row = dict(noise=noise, group=g, metric=name, n=rep)
            for j, title in enumerate(("centre", "outer", "difference")):
                row[title] = vals[0, j]
                row[title + "_lo"], row[title + "_hi"] = np.quantile(vals[1:, j], [0.025, 0.975])
            out.append(row)
    return out


def strata(x, split):
    return np.searchsorted([0.8, 1.0], x.host_msun.to_numpy(), side="right") * (
        2 if split else 1
    ) + (x.near.to_numpy(dtype=int) if split else 0)


def period_counts(obs, split):
    idx = NBIN * strata(obs, split) + np.searchsorted(
        PERIOD_EDGES, obs.days.to_numpy(), side="right"
    )
    return np.bincount(idx, minlength=(6 if split else 3) * NBIN).reshape(-1, NBIN)


def score_experiment(obs, x, idx, rep, *, label=None, seed_offset=0, noise_override=None):
    name, noise, split, scheme = EXPTS[idx]
    if label is not None:
        name = label
    if noise_override is not None:
        noise = noise_override
    d = x[x.selected & x.noise.eq(noise)].copy()
    d["stratum"] = strata(d, split)
    y = period_counts(obs, split)
    sizes = y.sum(axis=1)
    n = len(sizes)
    seed = 261231003 + idx + seed_offset
    folds = divide(d, scheme)
    tr, ca, te = [Response(q, n) for q in folds]
    engine = Search(tr)
    cuts, crit = critical(engine, ca, sizes, rep, seed, "standard")
    extra = cuts.copy()
    if idx in (0, 1):
        # Resample complete schedules within the calibration fold before a fresh mock survey.
        for j, law in enumerate(NULL_LAWS):
            sim = perturbed(
                folds[1],
                ca,
                law,
                sizes,
                rep,
                np.random.default_rng([seed, j, 321]),
                "schedule_weights",
            )
            scores = engine.score(sim)
            for k in KEYS:
                if k == "feature" and law.family != "smooth":
                    continue
                p = float(quantile95(scores[k]))
                extra[k] = max(extra[k], p)
                crit.append(
                    dict(
                        test=k,
                        truth=law.name,
                        p95=p,
                        critical=cuts[k],
                        replicates=rep,
                        perturbed=True,
                    )
                )
    for row in crit:
        row.update(
            experiment=name, guarded=extra[row["test"]], perturbed=row.get("perturbed", False)
        )
    laws = NULL_LAWS + SIGNALS + (STRESS if idx == 0 else ())
    power = []
    for j, law in enumerate(laws):
        r = evaluate(engine, te, law, sizes, rep, [seed, 2, j], extra)
        power.append(dict(experiment=name, **r))
    fit, best, models = engine.observed(y)
    for row in models:
        row["experiment"] = name
    b = int(fit["best"][0])
    dev = fit["deviance"][0]
    details = []
    for j, (what, p) in enumerate(
        [("training", engine.p[b].reshape(n, NBIN)), ("test", te.prob(best))]
    ):
        yy = draw_surveys(np.random.default_rng([seed, 3, j]), p, sizes, rep)
        sim = engine.score(yy)["deviance"]
        info = dict(
            experiment=name,
            check=what,
            stars=len(obs),
            train=len(folds[0]),
            calibrate=len(folds[1]),
            test=len(folds[2]),
            train_hosts=folds[0].star.nunique(),
            test_hosts=folds[2].star.nunique(),
            best=best.family,
            centre=best.centre,
            width=best.width,
            strength=best.strength,
            trend=best.trend,
            deviance=dev,
            expected=np.median(sim),
            p95=np.percentile(sim, 95),
            exceed=int((sim >= dev).sum()),
            replicates=rep,
            tail=(1 + (sim >= dev).sum()) / (rep + 1),
        )
        for k in KEYS:
            info[k] = fit[k][0]
            info[k + "_unadjusted"] = cuts[k]
            info[k + "_cut"] = extra[k]
        details.append(info)
    print(
        name,
        best.family,
        "D",
        round(dev, 2),
        "tail",
        details[1]["tail"],
        "linear",
        round(details[1]["linear"], 2),
        "threshold",
        round(extra["linear"], 2),
        flush=True,
    )
    return crit, power, models, details


def predictions(obs, x, rep):
    counts = period_counts(obs, False).sum(axis=1)
    modes = [
        multiple_modes(obs.loc[obs.group.eq(g), "days"].to_numpy()[None, :])[0] for g in GROUPS
    ]
    obsratio = modes[2] / modes[0]
    centre = int(obs.fit_band.eq("centre").sum())
    table = []
    rows = []
    for j, (name, noise, split, _) in enumerate(EXPTS[:3]):
        d = x[x.selected & x.noise.eq(noise)].copy()
        d["stratum"] = strata(d, split)
        sizes = period_counts(obs, split).sum(axis=1)
        for i, k in enumerate(
            (
                "flat",
                "period_1400_x2",
                "period_1400_x5",
                "radius_x2",
                "linear_x2",
                "linear_x5",
                "linear_peak_only",
                "quadratic_x5",
                "flat_knee",
                "linear_x2_knee",
            )
        ):
            res, summary = single(
                name, d, LAW[k], sizes, rep, [901224, j, i], obsratio, [], counts, centre
            )
            rows.extend(res)
            table.append(summary)
    return rows, table


def run(folder, dest, rep):
    a = sample_frame(folder)[0]
    obs = observed(a)
    x = trials(folder)
    twins = trials(folder, "twins")
    write(exposure(x, a, "planets") + exposure(twins, a, "twins"), "volume_efficiency", dest)
    write(paired(x), "volume_efficiency_bootstrap", dest)
    p, stats = predictions(obs, x, rep)
    write(p, "volume_peaks", dest)
    write(stats, "volume_ratios", dest)
    tables = [[], [], [], []]
    for idx in range(len(EXPTS)):
        for a, b in zip(tables, score_experiment(obs, x, idx, rep)):
            a.extend(b)
    for key, table in zip(("critical", "power", "fits", "adequacy"), tables):
        write(table, "volume_" + key, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    a = p.parse_args()
    run(a.folder, a.out, a.rep)
