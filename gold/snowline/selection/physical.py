"""Selection-normalized sensitivity tests using physical orbits integrated over the retained epochs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from audit import INPUT, OUTPUT, checked, observed, write, require
from joint import FRACTIONS, masks
from model import Response, attach_strata, log_radius, nuisance, trend, SLOPES, A1400, P0
from orbit_integrals import LOG_P, LOG_M, PARTS, SUMMARY, OUTPUT_DRAWS, output_name
from volume import VOLUME
from volume_catalogue import sample_frame, observed as survey_observed
from volume_joint import components, integral, empty_trials, LAWS, FGRID, TWINS
from volume_power import trials

N_CELL = 12
NAMES = ["combined", "run_a", "run_b"]


def population_weight(host, draws, laws=LAWS, eccentricity_weight=None):
    """Density ratio integrated under a flat-in-log-mass, flat-in-log-period dark posterior."""
    host = np.asarray(host, dtype=np.float64)
    n = len(host)
    require(draws.shape[:3] == (n, PARTS, 3), "Unexpected posterior shape")
    result = np.empty((len(laws), n, PARTS))
    for start in range(0, n, 40):
        where = slice(start, start + 40)
        h = host[where]
        p, e, m = np.asarray(draws[where], dtype=float).transpose(2, 0, 1, 3)
        # Frequency alignment is exact at fixed period, including companion mass for the other laws.
        v = h[:, None, None]
        loga = log_radius(p, v, m)
        coords = {
            k: ((2.0 / 3.0) * np.log10(p / P0) if k == "period" else loga - a * np.log10(v))
            for k, a in SLOPES.items()
        }
        prior = {
            k: nuisance(m.ravel(), np.broadcast_to(v, m.shape).ravel(), e.ravel(), k).reshape(
                m.shape
            )
            for k in {law.prior for law in laws}
        }
        if eccentricity_weight is not None:
            require(
                set(prior) == {"standard"}
                and eccentricity_weight.shape == (n, PARTS, OUTPUT_DRAWS),
                "Only reweight a uniform eccentricity distribution, once per physical draw",
            )
            prior["standard"] *= eccentricity_weight[where]
        previous, base, bump = None, None, None
        for j, law in enumerate(laws):
            if law.family == "smooth":
                avg = np.mean(prior[law.prior] * trend(p, law.trend), axis=2)
            else:
                require(law.trend == "flat", "Unexpected underlying trend")
                key = (law.prior, law.family, law.centre, law.width)
                if key != previous:
                    u = (coords[law.family] - np.log10(law.centre / 2.7)) / law.width
                    base = prior[law.prior].mean(2)
                    bump = np.mean(prior[law.prior] * np.exp(-0.5 * u * u), axis=2)
                    previous = key
                avg = base + law.strength * bump
            result[j, where] = avg * (LOG_M * LOG_P / integral(h, law))[:, None]
    require((result > 0).all() and np.isfinite(result).all(), "Bad population weight")
    return result


def load_draws(case, d):
    with np.load(output_name(INPUT) / (case + ".npz"), allow_pickle=False) as z:
        np.testing.assert_array_equal(d.source_id, z["source_id"])
        np.testing.assert_allclose(d.host_msun, z["host"], rtol=1.0e-11)
        np.testing.assert_array_equal(z["fields"], np.array(SUMMARY))
        samples, metrics = z["draws"], z["metrics"]
    require(samples.shape == (len(d), PARTS, 3, OUTPUT_DRAWS), "Physical draw shape")
    k = {key: metrics[:, :, j] for j, key in enumerate(SUMMARY)}
    np.testing.assert_allclose(
        k["origin_days"], d.days.to_numpy()[:, None] * np.ones((1, PARTS)), rtol=1.0e-6
    )
    return samples, k


def refine(case, d, draws, k, weight):
    from refine_orbits import needed, EXTRA

    with np.load(output_name(INPUT) / "refinement.npz", allow_pickle=False) as f:
        np.testing.assert_array_equal(np.unique(f["source_id"]), needed())
        v = f["design"] == case
        sid = f["source_id"][v]
        ix = pd.Index(d.source_id).get_indexer(sid)
        require((ix >= 0).all() and len(ix) == len(set(ix)), "Wrong refined source")
        np.testing.assert_allclose(d.host_msun.iloc[ix], f["host"][v], rtol=1.0e-11)
        stats = f["metrics"][v]
        if not len(ix):
            return []
        require((stats[:, :, 0] == EXTRA).all(), "Wrong number of refinement draws")
        samples = f["draws"][v]
    refined = population_weight(d.host_msun.to_numpy()[ix], samples)
    old = next(integrated(k, weight))[1]
    delta = pd.DataFrame(
        dict(
            case=case,
            source_id=sid,
            original_min_dark=k["dark_ess"][ix].min(1),
            original_min_twin=k["twin_ess"][ix].min(1),
            prior_dark_weight=k["dark_max"][ix].max(1),
        )
    )
    draws[ix] = samples
    for j, key in enumerate(SUMMARY):
        k[key][ix] = stats[:, :, j]
    weight[:, ix] = refined
    new = next(integrated(k, weight))[1]
    delta["final_min_dark"] = k["dark_ess"][ix].min(1)
    delta["final_min_twin"] = k["twin_ess"][ix].min(1)
    delta["final_dark_weight"] = k["dark_max"][ix].max(1)
    delta["change_in_log_odds"] = new[1][ix] - old[1][ix]
    delta["largest_log_law_shift"] = np.abs(new[0][:, ix] - old[0][:, ix]).max(0)
    return delta.to_dict("records")


def integrated(k, weight):
    """Return likelihoods relative to each source's log-flat dark companion fit."""
    ld, lt = k["dark_log"], k["twin_log"]
    for idx, name in enumerate(NAMES):
        use = slice(None) if idx == 0 else slice(idx - 1, idx)
        total = logsumexp(ld[:, use], axis=1)
        mix = np.exp(ld[:, use] - total[:, None])
        dark = np.sum(weight[:, :, use] * mix[None, :, :], axis=2)
        empty = np.log(mix.shape[1]) - total
        twin = logsumexp(lt[:, use], axis=1) - total
        yield name, (np.log(dark), twin, empty)


def describe(case, d, draws, k, weight):
    ld, lt = k["dark_log"], k["twin_log"]
    ldif = np.abs(ld[:, 0] - ld[:, 1])
    valid = np.all(np.isfinite(lt), axis=1)
    dt = np.full(len(d), np.nan)
    dt[valid] = np.abs(np.diff((lt - ld)[valid], axis=1))[:, 0]
    pm = np.median(draws[:, :, 0], axis=2)
    w = np.abs(np.log(weight[:, :, 0] / weight[:, :, 1])).max(axis=0)
    out = pd.DataFrame(
        dict(
            case=case,
            source_id=d.source_id,
            host_msun=d.host_msun,
            period=d.days,
            days_a=pm[:, 0],
            days_b=pm[:, 1],
            min_dark_eff=k["dark_ess"].min(1),
            min_twin_eff=k["twin_ess"].min(1),
            max_dark_weight=k["dark_max"].max(1),
            max_twin_weight=k["twin_max"].max(1),
            dark_relative_change=ldif,
            log_twin_dark_change=dt,
            max_log_law_change=w,
            max_remote_weight=k["dark_remote"].max(1),
            log_twin_dark=logsumexp(lt, axis=1) - logsumexp(ld, axis=1),
        )
    )
    row = dict(
        case=case,
        n=len(d),
        replications=PARTS,
        retained=OUTPUT_DRAWS,
        attempted=k["proposals"].sum(),
        valid=k["valid"].sum(),
        effective_min=out.min_dark_eff.min(),
        effective_median=out.min_dark_eff.median(),
        less100=(out.min_dark_eff < 100).sum(),
        twin_support=valid.sum(),
        twin_less100=(out.min_twin_eff < 100).sum(),
        weight_over_10pct=(out.max_dark_weight > 0.10).sum(),
        period_change_5pct=(abs(pm[:, 0] / pm[:, 1] - 1.0) > 0.05).sum(),
        period_change_fit_5pct=(abs(np.mean(pm, axis=1) / out.period - 1.0) > 0.05).sum(),
        twin_median=np.nanmedian(dt),
        twin_p95=np.nanquantile(dt, 0.95),
        max_change_median=np.median(w),
        max_change_p95=np.quantile(w, 0.95),
        max_change_peak=w.max(),
    )
    return out, row


def data_frames(case):
    if case == "survey":
        full = sample_frame()[0]
        obs = survey_observed(full)
        n = full.loc[full.eligible].groupby("stratum").size().reindex(range(N_CELL)).to_numpy()
    else:
        obs = attach_strata(observed(), "target", True)
        obs["stratum"] = 2 * obs.stratum + obs.half
        n = None
    d = obs.sort_values("source_id").reset_index(drop=True)
    k = np.bincount(d.stratum, minlength=N_CELL)
    require(len(k) == N_CELL and k.min() > 0, "Empty stellar group")
    return d, n, k


def target_selection(noise):
    """Absolute selection frequencies on candidate schedules. Conditional use only."""
    results = []
    for profile in ("target", "twins"):
        z = checked(profile)
        q = z[z.noise.eq(noise) & z.injected].copy()
        x = attach_strata(q, "target", True)
        x["stratum"] = 2 * x.stratum + x.half
        n = x.groupby("stratum").star.nunique().reindex(range(N_CELL)).values * x.block.nunique()
        v = x.loc[x.selected]
        r = Response(v, N_CELL)
        if profile == "target":
            a, h = np.unique(r.host, return_inverse=True)
            s = np.stack(
                [
                    np.bincount(
                        r.group, weights=r.weight(law) / integral(a, law)[h], minlength=N_CELL
                    )
                    / n
                    for law in LAWS
                ]
            )
            results.append(s)
        else:
            results.append(np.bincount(r.group, weights=r.area / LOG_P, minlength=N_CELL) / n)
    require(all(np.all((t > 0) & (t < 1)) for t in results), "Insufficient candidate signal")
    return (*results, np.zeros(N_CELL))


def survey_selection(noise):
    x, t, b = trials(), trials(profile="twins"), empty_trials(VOLUME)
    q = components((x, t, b), noise, [0, 1, 2])
    return q.s.sum(axis=2), q.t.sum(axis=1), q.b.sum(axis=1)


def design(case):
    if case == "target":
        u = np.array(FRACTIONS)
        return u, (1.0 - u)[:, None]
    return TWINS, (1.0 - TWINS[:, None]) * FGRID[None, :]


def likelihood(case, data, cell, n, k, rates, allow_empty):
    """Per-cell log score for each population law, twin fraction and dark fraction."""
    s, t, b = rates
    ld, lt, l0 = data
    u, f = design(case)
    v = u[:, None]
    out = np.empty((N_CELL, len(s), *f.shape))
    with np.errstate(divide="ignore"):
        lf, lu = np.log(f), np.log(v)
        lnull = np.log(np.maximum(0.0, 1.0 - f - v)) if allow_empty else np.full(f.shape, -np.inf)
    require(np.all((s > 0) & (s < 1)) and np.all((t > 0) & (t < 1)), "Invalid companion response")
    for c in range(N_CELL):
        sel = np.flatnonzero(cell == c)
        require(len(sel) == k[c], "Changed detections")
        if case == "target":
            # Here u is a share of detected companions in each stratum.
            a = ld[:, sel] - np.log(s[:, c, None])
            z = lt[sel] - np.log(t[c])
            val = np.logaddexp(
                a[:, None, None, :] + lf[None, :, :, None],
                z[None, None, None, :] + lu[None, :, :, None],
            ).sum(-1)
        else:
            # Here f and u are pre-selection shares. No extra selection factor on measured data.
            bg = np.logaddexp(lt[sel] + lu[:, :, None], l0[sel] + lnull[:, :, None])
            val = np.logaddexp(
                ld[:, sel][:, None, None, :] + lf[None, :, :, None], bg[None, :, :, :]
            ).sum(-1)
            missed = (
                f[None, :, :] * s[:, c, None, None]
                + v * t[c]
                + ((1.0 - f - v) * b[c] if allow_empty else 0.0)
            )
            val += (n[c] - k[c]) * np.log1p(-missed)
        out[c] = val
    return out


def best_indices(case, score, train, common):
    """Optimize on training cells only, with one twin parameter across all groups."""
    u, f = design(case)
    pieces = []
    for g in range(3):
        sub = train & (np.arange(N_CELL) // 4 == g)
        pieces.append(score[sub].sum(0))
    a = np.stack(pieces)
    if common:
        vals = a.sum(0)
        idx = vals.argmax(-1)
        val = vals.max(-1)
        idx = np.stack([idx] * 3, axis=-1)
    else:
        idx = np.moveaxis(a.argmax(-1), 0, -1)
        val = a.max(-1).sum(0)
    iu = val.argmax(1)
    jf = idx[np.arange(len(iu)), iu]
    values = val.max(1)
    require(np.isfinite(values).all(), "No finite model likelihood")
    pred = np.stack(
        [score[c, np.arange(len(iu)), iu, jf[:, c // 4]] for c in range(N_CELL)], axis=0
    )
    np.testing.assert_allclose(values, pred[train].sum(0), rtol=1.0e-10, atol=1.0e-8)
    return values, pred, u[iu], f[iu[:, None], jf]


def comparisons():
    meta = pd.DataFrame([vars(law) for law in LAWS])
    subset = masks(meta)
    for key in ("flat", "rising", "falling", "turnover"):
        subset[key + "_standard"] = np.flatnonzero((meta.name == key) & (meta.prior == "standard"))
    for key, family, pos in (
        ("nominal", "linear", 2.7),
        ("1400", "period", A1400),
        ("2p7au", "radius", 2.7),
    ):
        for amp in (1.0, 4.0):
            sel = (
                meta.family.eq(family)
                & meta.prior.eq("standard")
                & meta.strength.eq(amp)
                & meta.centre.eq(pos)
                & meta.width.eq(0.075)
            )
            subset[key + "_x" + str(int(amp) + 1)] = np.flatnonzero(sel)
    require(all(len(x) > 0 for x in subset.values()), "Undefined comparison")
    return subset


def comparisons_by_fold(case, score, k, head):
    subsets = comparisons()
    index = np.arange(N_CELL)
    folds = {"full": np.zeros(N_CELL, dtype=bool), "sky0": index % 2 == 0, "sky1": index % 2 == 1}
    for g, name in enumerate(("low", "mid", "high")):
        folds[name] = index // 4 == g
    for fold, test in folds.items():
        # Holding out an entire stellar group requires a shared companion normalization.
        common = fold in ("low", "mid", "high")
        train = ~test
        val, pred, u, f = best_indices(case, score, train, common)
        use = train if fold == "full" else test
        base = subsets["static"]
        static = base[val[base].argmax()]
        for key, v in subsets.items():
            j = v[val[v].argmax()]
            ell = pred[use, j].sum()
            diff = ell - pred[use, static].sum()
            yield dict(
                **head,
                fold=fold,
                common=common,
                evaluation_stars=int(k[use].sum()),
                comparison=key,
                index=j,
                **vars(LAWS[j]),
                twin=u[j],
                fraction_low=f[j, 0],
                fraction_mid=f[j, 1],
                fraction_high=f[j, 2],
                relative_training=val[j] - val[static],
                relative_evaluation=diff,
                score=ell,
                training_regret=val.max() - val[j]
            )


def run(dest, prepare=False, only=None):
    summary, profiles, fits, response, changes = [], [], [], [], []
    for case in ("target", "survey") if only is None else (only,):
        d, n, k = data_frames(case)
        draws, metrics = load_draws(case, d)
        weight = population_weight(d.host_msun, draws)
        pilot = next(integrated(metrics, weight))[1]
        changes.extend(refine(case, d, draws, metrics, weight))
        a, b = describe(case, d, draws, metrics, weight)
        profiles.append(a)
        summary.append(b)
        print("Integral checks", b, flush=True)
        if prepare:
            continue
        for noise in ("synthetic", "residual"):
            rate = target_selection(noise) if case == "target" else survey_selection(noise)
            for c in range(N_CELL):
                response.append(
                    dict(
                        case=case,
                        noise=noise,
                        stratum=c,
                        selected=k[c],
                        stars=np.nan if n is None else n[c],
                        dark_flat=rate[0][0, c],
                        dark_low=rate[0][:, c].min(),
                        dark_high=rate[0][:, c].max(),
                        twin=rate[1][c],
                        empty=rate[2][c],
                    )
                )
            for estimate, info in [*integrated(metrics, weight), ("initial", pilot)]:
                for bg in [False] if case == "target" else [False, True]:
                    grid = likelihood(case, info, d.stratum.to_numpy(), n, k, rate, bg)
                    head = dict(case=case, noise=noise, method=estimate, empty=bg)
                    fits.extend(comparisons_by_fold(case, grid, k, head))
            print("Scored", case, noise, flush=True)
    write(pd.concat(profiles, ignore_index=True), "physical_stars", dest)
    write(summary, "physical_checks", dest)
    write(changes, "physical_refinement", dest)
    if prepare:
        return
    write(response, "physical_selection", dest)
    z = pd.DataFrame(fits)
    write(z, "physical_profiles", dest)
    z = z.loc[z.fold.ne("full")].copy()
    z["test"] = np.where(z.fold.str.startswith("sky"), "sky", "mass")
    keys = ["case", "noise", "method", "empty", "test", "comparison"]
    rows = z.groupby(keys, as_index=False).agg(
        folds=("fold", "size"),
        detections=("evaluation_stars", "sum"),
        delta_log_score=("relative_evaluation", "sum"),
        min_fold=("relative_evaluation", "min"),
        max_fold=("relative_evaluation", "max"),
    )
    write(rows, "physical_predict", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--check-only", action="store_true")
    p.add_argument("--only", choices=["survey", "target"])
    a = p.parse_args()
    run(a.out, a.check_only, a.only)
