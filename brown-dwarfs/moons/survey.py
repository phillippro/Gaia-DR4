"""Survey driver. All period searches fit one source at a time."""
import hashlib
import json
import platform
from collections import Counter

import numpy as np
import pandas as pd
import scipy

from download import ROOT, batches, check
from epochs import blocks, read_file, select
from search import MAX_DAY, MIN_DAY, Scan, dark_mass, null_design, reflex, tail

SEED = 24122026
N_NULL = 9999
NOISE = ("wild", "gaussian")


def load_visits(root, names=None):
    frames, counts, blends = [], {}, {}
    for name, ids in batches().items():
        if names is not None and name not in names:
            continue
        path = root / f"{name}.csv"
        _, missing = check(path, ids)
        d, n, b = read_file(path)
        if len(d):
            frames.append(d)
        counts.update(n)
        blends.update(b)
        for sid in missing:
            counts[sid] = blends[sid] = 0
    visits = pd.concat(frames, ignore_index=True)
    if visits.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Repeated input transit")
    return visits.sort_values(["source_id", "day"]), counts, blends


def groupid(t):
    return (
        int(t.ucdc_system)
        if pd.notna(t.ucdc_system)
        else min(int(t.source_id), int(t.companion_id))
    )


def prepare(meta, d, counts, blends, catalog):
    samples, rows, groups = {}, [], {}
    for t in meta.itertuples():
        sid = t.source_id
        if sid not in counts:
            continue
        v = d[d.source_id == sid].copy()
        long = None
        if t.nss_period > MAX_DAY:
            o = catalog.loc[sid]
            long = (o.period, o.eccentricity, o.t_periastron)
        order = 2 if long is None else 1
        chosen, selection = select(v, order)
        if counts[sid] == 0:
            state = "no epoch data"
        elif t.pair_check != "consistent":
            state = "pair " + t.pair_check
        elif selection not in ("single", "mixed"):
            state = selection
        elif np.ptp(chosen.day.to_numpy()) < 900:
            state = "short span"
        else:
            state = "search"
        row = dict(
            source_id=sid,
            name=t.name,
            tier=t.tier,
            state=state,
            raw_transits=counts[sid],
            blended=blends[sid],
            visits_unblended=len(v),
            multi=int(v.multi.sum()),
            choice=selection,
            visits=len(chosen),
            ccd=int(chosen.n.sum()),
            blocks7=len(np.unique(blocks(chosen.day.to_numpy()))) if len(chosen) else 0,
            span_days=np.ptp(chosen.day.to_numpy()) if len(chosen) else np.nan,
            median_sigma=chosen.sigma.median(),
            long_orbit_days=t.nss_period if long else np.nan,
        )
        rows.append(row)
        if state == "search":
            samples[sid] = (chosen, order, long)
            groups.setdefault(groupid(t), []).append(sid)
    shared = {}
    for sys, ids in groups.items():
        days = np.unique(np.concatenate([samples[sid][0].day.to_numpy() for sid in ids]))
        group = blocks(days)
        for sid in ids:
            shared[sid] = (
                sys,
                group[np.searchsorted(days, samples[sid][0].day.to_numpy())],
                int(group[-1] + 1),
            )
    return pd.DataFrame(rows), samples, shared


def model(sample, **kwargs):
    d, order, long = sample
    return Scan(d, null_design(d, order, long), **kwargs)


def draw(s, sid, shared, kind, n, stage=0):
    sys, idx, nblock = shared
    key = sys if kind == "wild" else int(sid)
    rng = np.random.default_rng([SEED, stage, NOISE.index(kind), key])
    return s.noise(rng, n, kind, group=(idx, nblock))


def calibrate(s, sid, group, n, cache):
    # Protect restarts against stale nulls, including changes in sign sharing.
    sig = hashlib.sha256()
    sig.update(np.asarray([n, SEED, group[0], group[2]], np.int64).tobytes())
    for a in [group[1], s.t, s.freq, s.sigma, s.x, s.data.y.to_numpy()]:
        sig.update(np.ascontiguousarray(a).tobytes())
    for path in ["search.py", "epochs.py", "survey.py"]:
        sig.update((ROOT / path).read_bytes())
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / (sid + "-" + sig.hexdigest()[:16] + ".npz")
    if f.exists():
        with np.load(f, allow_pickle=False) as a:
            return {kind: a[kind] for kind in NOISE}
    result = {k: s.maxima(draw(s, sid, group, k, n)) for k in NOISE}
    if any(not np.isfinite(a).all() for a in result.values()):
        raise ValueError("Invalid simulation output")
    np.savez(f, **result)
    return result


def diagnostics(s, sample, all_visits, p):
    """Fixed-frequency sensitivity tests. Never recalibrate by choosing a variant."""
    d, order, long = sample
    base = blocks(d.day.to_numpy())
    trials = [
        ("equal weight", d, order, False, True, long),
        ("scan harmonics", d, order, True, False, long),
        ("all unblended", all_visits, order, False, False, long),
        ("motion degree " + str(order + 1), d, order + 1, False, False, long),
        ("linear sky", d, 1, False, False, long),
    ]
    if long:
        trials.append(("no catalog orbit", d, 2, False, False, None))
    out = []
    for label, data, degree, harmonic, equal, slow in trials:
        z = Scan(
            data,
            null_design(data, degree, slow, harmonics=harmonic),
            sigma=np.ones(len(data)) if equal else None,
            build=False,
        )
        alt = z.fixed(p)
        out.append(
            dict(
                variant=label,
                visits=len(data),
                score=alt["score"],
                alpha_mas=alt["alpha_mas"],
                rms_mas=alt["rms_mas"],
            )
        )
    # Block deletion at the same frequency, refitting all sky terms and waves.
    omitted = []
    for g in np.unique(base):
        cut = d.loc[base != g]
        if len(cut) <= s.x.shape[1] + 4:
            continue
        z = Scan(cut, null_design(cut, order, long), build=False)
        a = z.fixed(p)
        omitted.append((a["score"], a["alpha_mas"], len(cut), d.loc[base == g, "day"].min()))
    if omitted:
        val, alpha, n, t = min(omitted)
        out.append(
            dict(
                variant="worst block removed",
                visits=n,
                score=val,
                alpha_mas=alpha,
                removed_start_day=t,
            )
        )
    return out


def run(meta, visits, audit, samples, shared, root, out, n=N_NULL, cache=None):
    cache = root / "null" if cache is None else cache
    peaks, tests, envelopes, status, trials = [], [], [], [], {}
    observations = {sid: v for sid, v in visits.groupby("source_id")}
    ranked = meta[meta.source_id.isin(samples)].copy()
    ranked["priority"] = np.where(
        ranked.tier == "benchmark", 0, np.where(ranked.tier == "model", 1, 2)
    )
    ranked = ranked.sort_values(["priority", "source_id"])
    for i, t in enumerate(ranked.itertuples(), 1):
        sid = t.source_id
        sample = samples[sid]
        s = model(sample)
        idx = s.peaks()
        raw = s.refine(idx[0])
        alts = diagnostics(s, sample, observations[sid], raw["day"])
        tests.extend(dict(source_id=sid, name=t.name, **a) for a in alts)
        trials[sid] = calibrate(s, sid, shared[sid], n, cache)
        print(
            f"{i}/{len(ranked)} {t.name} {raw['day']:.5f} d score={raw['grid_score']:.3f} "
            f"wild={tail(trials[sid]['wild'],raw['grid_score']):.5f}",
            flush=True,
        )
        status.append(
            dict(
                source_id=sid,
                rms0_mas=s.rms,
                red_chi2=s.chi / s.df0,
                max_leverage=s.h.max(),
                df0=s.df0,
                n_freq=len(s.freq),
                shared_blocks=shared[sid][2],
            )
        )
        for rank, j in enumerate(idx, 1):
            r = raw if rank == 1 else s.refine(j)
            peaks.append(
                dict(
                    source_id=sid,
                    name=t.name,
                    tier=t.tier,
                    rank=rank,
                    **r,
                    dark_mj=dark_mass(r["day"], r["alpha_mas"], t.mass_for_sim_mj, t.parallax_mas),
                )
            )
        if np.isfinite(t.mass_for_sim_mj):
            # Restricted list is for interpretation only. Compare to the full
            # grid nulls, which include all amplitudes and periods.
            cap = min(13.0, 0.3 * t.mass_for_sim_mj)
            allowed = s.alpha <= reflex(s.period, cap, t.mass_for_sim_mj, t.parallax_mas)
            if allowed.any():
                j = int(np.argmax(np.where(allowed, s.stat, -1.0)))
                peaks.append(
                    dict(
                        source_id=sid,
                        name=t.name,
                        tier=t.tier,
                        rank=0,
                        day=s.period[j],
                        grid_day=s.period[j],
                        grid_score=s.stat[j],
                        grid_gain=s.gain[j],
                        alpha_mas=s.alpha[j],
                        dark_mj=dark_mass(
                            s.period[j], s.alpha[j], t.mass_for_sim_mj, t.parallax_mas
                        ),
                    )
                )
        # Display only. Preserve actual maximum per log bin, not an average.
        bins = np.floor(150 * np.log10(s.period)).astype(int)
        j = np.sort(np.unique(bins[np.argsort(-s.stat)], return_index=True)[1])
        k = np.sort(np.argsort(-s.stat)[j])
        envelopes.append(
            pd.DataFrame(
                dict(source_id=sid, period_d=s.period[k], score=s.stat[k], alpha_mas=s.alpha[k])
            )
        )
    result = pd.DataFrame(peaks)
    audit = audit.merge(pd.DataFrame(status), on="source_id", how="left")
    bench = set(ranked.loc[ranked.tier == "benchmark", "source_id"])
    summary = dict(
        n_targets=len(meta),
        n_systems=len({g[0] for g in shared.values()}),
        pair_consistent=int((meta.pair_check == "consistent").sum()),
        states=dict(Counter(audit.state)),
        n_search=len(trials),
        n_benchmark=len(bench),
        n_null=n,
        seed=SEED,
        period_days=[MIN_DAY, MAX_DAY],
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        calibration={},
    )
    for kind in NOISE:
        full = np.maximum.reduce([q[kind] for q in trials.values()])
        top = np.maximum.reduce([trials[key][kind] for key in sorted(bench)])
        result[kind + "_fap"] = [
            tail(trials[r.source_id][kind], r.grid_score) for r in result.itertuples()
        ]
        result[kind + "_all"] = [tail(full, z) for z in result.grid_score]
        result[kind + "_bench"] = [
            tail(top, r.grid_score) if r.source_id in bench else np.nan for r in result.itertuples()
        ]
        summary["calibration"][kind] = {
            "all_99": float(np.quantile(full, 0.99, method="higher")),
            "benchmark_99": float(np.quantile(top, 0.99, method="higher")),
        }
    for name, frame in [
        ("visits", audit),
        ("peaks", result[result["rank"] > 0]),
        ("amplitude_screen", result[result["rank"] == 0]),
        ("checks", pd.DataFrame(tests)),
        ("envelopes", pd.concat(envelopes)),
    ]:
        frame.dropna(axis=1, how="all").to_csv(
            out / f"{name}.csv", index=False, float_format="%.10g"
        )
    first = result[result["rank"] == 1]
    summary["transits"] = int(audit.loc[audit.state == "search", "visits"].sum())
    summary["ccd"] = int(audit.loc[audit.state == "search", "ccd"].sum())
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    first.sort_values("grid_score", ascending=False).merge(
        audit.drop(columns=["name", "tier"]), on="source_id", validate="one_to_one"
    ).to_csv(out / "survey.csv", index=False, float_format="%.10g")
    return summary
