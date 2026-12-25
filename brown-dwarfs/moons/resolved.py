"""Joint relative-astrometry checks with an independent time series for each reference."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import table
from download import ROOT, epochs, get, grouped_epochs, tap
from epochs import EPOCH, blocks, design, read_file, select
from followup import EB
from long_sensitivity import WINDOWS, correct
from orbit_limit import basis, best_fit, calibrate
from paired_astrometry import binary
from search import Scan, angular, dark_mass, reflex, score
from survey import N_NULL, NOISE


def inputs():
    with (ROOT / "pair_inputs.csv").open(newline="") as f:
        pairs = list(csv.DictReader(f))
    if len(pairs) != len({r["source_id"] for r in pairs}) or not all(
        r["source_id"].isdigit()
        and r["companion_id"].isdigit()
        and r["source_id"] != r["companion_id"]
        for r in pairs
    ):
        raise ValueError("Check joint search ID assignments")
    return pairs


def requests():
    batches = {}
    for r in inputs():
        key = r["reference_batch"]
        if key.startswith("counterpart"):
            batches.setdefault(key, []).append(r["companion_id"])
    for key in sorted(batches):
        ids = sorted(set(batches[key]))
        query = grouped_epochs if key == "counterpart3" else epochs
        yield key, query(ids), ids
    sids = sorted(set(r["companion_id"] for r in inputs()))
    for tab in ["nss_two_body_orbit", "nss_multiple_orbits"]:
        query = f"SELECT * FROM gaiadr4.{tab} WHERE source_id IN ({','.join(sids)})"
        yield "counterpart_" + tab, tap(query), None


def fetch(root, offline):
    return [get(root, k, url, offline, ids) for k, url, ids in requests()]


def orbit_map(root):
    """Each measured photocentre can have its own catalogue binary orbit."""
    parts = [
        f"{tag}_{suf}" for tag in ("inner", "near", "xp", "ucs") for suf in ("orbits", "multiple")
    ]
    parts += ["counterpart_nss_two_body_orbit", "counterpart_nss_multiple_orbits"]
    frames = [
        table(root, k)
        for k in parts
        if (root / (k + ".csv")).exists() and (root / (k + ".csv")).stat().st_size > 0
    ]
    orbit = pd.concat([f for f in frames if len(f)])
    orbit = orbit[orbit.solution_type.str.contains("Orbi|AstroSpectro") & orbit.period.notna()]
    orbit = orbit.sort_values(["source_id", "solution_type"]).drop_duplicates("source_id")
    known = {}
    for r in orbit.itertuples():
        ecc = 0.0 if not np.isfinite(r.eccentricity) else r.eccentricity
        peri = 0.0 if not ecc else r.t_periastron
        if not np.isfinite([ecc, peri]).all() or not 0 <= ecc < 1:
            raise ValueError(f"Check binary orbit {r.source_id}")
        degree = 3 if "Jerk" in r.solution_type else (1 if r.period > 300 else 2)
        known[r.source_id] = (degree, (r.period, ecc, peri))
    known[EB] = (2, binary(None, EB))
    return known


def shape(data, orbit):
    """Robust fixed Kepler template, including high-eccentricity references."""
    p, e, tp = orbit
    angle = 2.0 * np.pi * np.remainder((data.day.to_numpy() - EPOCH - tp) / p, 1.0)
    lo = angle - e
    hi = angle + e
    for _ in range(55):
        z = (lo + hi) * 0.5
        keep = z - e * np.sin(z) < angle
        lo[keep] = z[keep]
        hi[~keep] = z[~keep]
    if np.max(np.abs(z - e * np.sin(z) - angle)) > 1.0e-12:
        raise ArithmeticError("Binary template")
    c, s = np.cos(z) - e, np.sqrt(1 - e ** 2) * np.sin(z)
    return np.column_stack([data.u * c, data.u * s, data.v * c, data.v * s])


def motion(data, degree, orbit):
    x = design(data, degree)
    if orbit is not None:
        x = np.column_stack([x, shape(data, orbit)])
    return x


def stack(frames, options, target):
    """Join the two sky motions at parallax. The reference has zero trial motion.

    Sort both identifiers before constructing rows so that a pair examined
    twice has an identical null and the same random numbers in both directions.
    """
    keys = sorted(frames)
    if len(keys) != 2 or target not in keys:
        raise ValueError("Expected two components")
    parts = []
    designs = []
    scales = {}
    for sid in keys:
        d = frames[sid].copy().reset_index(drop=True)
        x = motion(d, *options[sid])
        base = Scan(d, x, build=False)
        scales[sid] = base.scale
        d["sigma"] *= base.scale
        if sid != target:
            d = d.assign(u=0.0, v=0.0)
        parts.append(d)
        designs.append(x)
    a, b = designs
    obs = pd.concat(parts, ignore_index=True)
    x = np.zeros((len(obs), a.shape[1] + b.shape[1] - 1))
    x[: len(a), : a.shape[1]] = a
    x[len(a) :, a.shape[1] :] = np.delete(b, 4, axis=1)
    x[len(a) :, 4] = b[:, 4]
    perm = np.argsort(obs.day.to_numpy(), kind="stable")
    s = Scan(obs.iloc[perm].reset_index(drop=True), x[perm], build=False)
    return s, scales


def unambiguous(a, b):
    """Use only unique one-to-one matches under the short-baseline cuts."""
    ta, ua, va = a[["day", "u", "v"]].to_numpy().T
    tb, ub, vb = b[["day", "u", "v"]].to_numpy().T
    ok = (np.abs(ta[:, None] - tb) < 60.0 / 86400.0) & (
        (ua[:, None] * ub + va[:, None] * vb) > 0.999999
    )
    clean = ok & (ok.sum(axis=0) == 1) & (ok.sum(axis=1)[:, None] == 1)
    ia, ib = np.nonzero(clean)
    return (
        a.iloc[ia].reset_index(drop=True),
        b.iloc[ib].reset_index(drop=True),
        int(ok.sum() - clean.sum()),
    )


def contrast_data(frames, options, sid, ref):
    """Matched-visit differences and nuisance columns, with no orbit selection."""
    a, b = frames[sid], frames[ref]
    d, r, discarded = unambiguous(a, b)
    info = dict(matched=len(d), discarded_pairs=discarded, diff_status="sparse")
    if len(d) < 20 or np.ptp(d.day.to_numpy()) < 900 or blocks(d.day.to_numpy())[-1] + 1 < 12:
        return info, None
    order = max(options[sid][0], options[ref][0], 2)
    # Correct for the small difference of scan direction and observation time
    # in the reference motion. Allow the two colour terms to vary independently.
    x = motion(b, *options[ref])
    params = np.linalg.lstsq(x / b.sigma.to_numpy()[:, None], b.y / b.sigma, rcond=None)[0]
    count = 2 * options[ref][0] + 3
    correction = (design(r, order)[:, :count] - design(d, order)[:, :count]) @ params[:count]
    delta = d.assign(y=d.y - r.y + correction, sigma=np.hypot(d.sigma, r.sigma))
    trend = np.column_stack([design(delta, order), r.colour])
    for key, observed in [(sid, d), (ref, r)]:
        if options[key][1] is not None:
            trend = np.column_stack([trend, shape(observed, options[key][1])])
    if len(d) - trend.shape[1] < 8 or np.linalg.matrix_rank(trend) != trend.shape[1]:
        info["diff_status"] = "few degrees of freedom"
        return info, None
    s = Scan(delta, trend, build=False)
    info.update(diff_status="test", diff_dof=s.df0)
    return info, s


def contrast(frames, options, sid, ref, periods):
    """Matched-visit fixed-period scores. No period selection on differences."""
    info, s = contrast_data(frames, options, sid, ref)
    if s is None:
        return info
    for k, p in periods.items():
        fit = s.fixed(p)
        info[k + "_diff_score"] = fit["score"]
        info[k + "_diff_mas"] = fit["alpha_mas"]
    return info


def grid(s, span, window):
    low, high, k = {
        "short": (1.0, 300.0, 5),
        "two cycles": (300.0, min(900.0, span / 2), 20),
        "one cycle": (300.0, span, 40),
    }[window]
    n = int(np.ceil(k * span * (1.0 / low - 1.0 / high))) + 1
    s.build(np.linspace(1.0 / high, 1.0 / low, n))


def measured(job):
    root, row, frames, options, n = job
    sid, ref = row["source_id"], row["companion_id"]
    h, plx = row["host_mj"], row["parallax_mas"]
    cap = min(13.0, 0.3 * h)
    s, scales = stack(frames, options, sid)
    par = np.linalg.lstsq(s.w, s.data.y.to_numpy() / s.sigma, rcond=None)[0][4]
    labels = blocks(s.t)
    key = min(int(sid), int(ref))
    group = (key, labels, int(labels[-1] + 1))
    cache = root / "joint" / sid
    cache.mkdir(exist_ok=True, parents=True)
    trials = {k: [] for k in NOISE}
    profiles = []
    span = np.ptp(frames[sid].day.to_numpy())
    for window in WINDOWS:
        grid(s, span, window)
        limit = reflex(s.period, cap, h, plx)
        sys = basis(s)
        j, gain, c, iterations = best_fit(s, limit, sys)
        size = angular(c)[0]
        day = s.period[j]
        value = score(gain / s.chi, s.df0)
        peak = s.fixed(day)
        record = dict(
            source_id=sid,
            companion_id=ref,
            name=row["name"],
            tier=row["tier"],
            formal_pair=row["formal_pair"],
            host_mj=h,
            cap_mj=cap,
            parallax_mas=plx,
            visits=len(frames[sid]),
            reference_visits=len(frames[ref]),
            n_null=n,
            scale=scales[sid],
            ref_scale=scales[ref],
            dof=s.df0,
            groups=group[2],
            plx0=par,
            chi2=s.chi,
            target_order=options[sid][0],
            reference_order=options[ref][0],
            target_orbit=options[sid][1][0] if options[sid][1] else None,
            reference_orbit=options[ref][1][0] if options[ref][1] else None,
            window=window,
            grid_count=len(s.freq),
            grid_day=day,
            score=value,
            axis_mas=size,
            free_at_same_mas=s.alpha[j],
            dark_mj=dark_mass(day, size, h, plx),
            at_cap=size >= limit[j] * (1.0 - 1.0e-7),
            edge=j in (0, len(s.freq) - 1),
            near_annual=abs(1 / day - 1 / 365.25) < 0.5 / span,
            iterations=iterations,
            free_score=peak["score"],
            free_plx=peak["parallax_fit"],
        )
        info = contrast(frames, options, sid, ref, {"joint": day})
        record.update(info)
        profiles.append(record)
        # Use a common physical noise series for reciprocal tests of the same pair.
        sims = calibrate(cache, s, str(key), group, n, limit, sys)
        for law in NOISE:
            trials[law].append(sims[law])
        del sys
    print(
        "Shared parallax", row["name"], [round(float(x["score"]), 3) for x in profiles], flush=True
    )
    return profiles, trials


def load_jobs(root, out, n, preloaded_only=False):
    from collections import defaultdict

    ledger = table(out, "combined").set_index("source_id", drop=False)
    membership = table(out, "companions").set_index("source_id")
    previous = table(out, "optimal_residuals").set_index("source_id")
    if set(previous.index) != {r["source_id"] for r in inputs()}:
        raise ValueError("Unexpected single-source cohort")
    known = orbit_map(root)
    paths = defaultdict(set)
    for row in inputs():
        if preloaded_only and row["reference_batch"].startswith("counterpart"):
            continue
        paths[row["source_batch"]].add(row["source_id"])
        paths[row["reference_batch"]].add(row["companion_id"])
    pool = {}
    choices = {}
    for name, ids in paths.items():
        frame = read_file(root / (name + ".csv"))[0]
        for sid in ids:
            data = frame[frame.source_id == sid].sort_values("day")
            if data.duplicated("transit_id").any() or sid in pool:
                raise ValueError(f"Check reference assignment {name} {sid}")
            d, how = select(data, 2)
            pool[sid] = d.reset_index(drop=True)
            choices[sid] = how
    audit = []
    jobs = []
    grouping = {}
    for pair in inputs():
        sid, ref = pair["source_id"], pair["companion_id"]
        if preloaded_only and pair["reference_batch"].startswith("counterpart"):
            continue
        t = ledger.loc[sid].to_dict()
        t["formal_pair"] = membership.loc[sid, "formal_pair"]
        if (
            t["companion_id"] != ref
            or len(pool[sid]) != t["visits"]
            or int(pool[sid].n.sum()) != t["ccd"]
        ):
            raise ValueError(f"Check sample identity {sid}")
        options = {source: known.get(source, (2, None)) for source in (sid, ref)}
        if options[sid][0] != previous.loc[sid, "order"]:
            raise ValueError(f"Check orbit {sid}")
        row = dict(
            source_id=sid,
            name=t["name"],
            companion_id=ref,
            formal_pair=t["formal_pair"],
            choice=choices[sid],
            ref_choice=choices[ref],
            target_visits=len(pool[sid]),
            ref_visits=len(pool[ref]),
            reference_batch=pair["reference_batch"],
        )
        reason = choices[ref]
        if reason in ("single", "mixed"):
            reason = "test"
            for source in (sid, ref):
                if source in grouping and grouping[source] != min(sid, ref):
                    raise ValueError("Nonreciprocal comparison in a triple")
                grouping[source] = min(sid, ref)
                if len(pool[source]) - motion(pool[source], *options[source]).shape[1] < 8:
                    reason = "reference degrees of freedom"
        row["status"] = reason
        if reason == "test":
            frames = {k: pool[k] for k in options}
            transition = float(previous.loc[sid, "grid_day"])
            row["independent_day"] = transition
            row["independent_score"] = float(previous.loc[sid, "score"])
            independent = Scan(frames[sid], motion(frames[sid], *options[sid]), build=False)
            row["independent_free_score"] = independent.fixed(transition)["score"]
            trial, scales = stack(frames, options, sid)
            row["joint_free_score"] = trial.fixed(transition)["score"]
            row.update(contrast(frames, options, sid, ref, {"independent": transition}))
            jobs.append((root, t, frames, options, n))
        audit.append(row)
    return pd.DataFrame(audit), jobs


def process(root, out, offline, n, workers=1):
    manifest = fetch(root, offline)
    (out / "resolved_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
    summary, jobs = load_jobs(root, out, n)
    summary.to_csv(out / "resolved_inputs.csv", index=False, float_format="%.10g")
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            runs = list(pool.map(measured, jobs))
    else:
        runs = list(map(measured, jobs))
    rows = [r for stars, _ in runs for r in stars]
    arrays = {law: [x for _, trial in runs for x in trial[law]] for law in NOISE}
    data, cutoffs = correct(rows, arrays)
    data.to_csv(out / "resolved.csv", index=False, float_format="%.10g")
    cutoffs["pairs"] = len({tuple(sorted([r["source_id"], r["companion_id"]])) for r in rows})
    keep = [bool(r["formal_pair"]) for r in rows]
    selected = [row for row, ok in zip(rows, keep) if ok]
    selected_matrices = {
        key: [x for x, ok in zip(vals, keep) if ok] for key, vals in arrays.items()
    }
    formal, cuts = correct(selected, selected_matrices)
    formal.to_csv(out / "resolved_formal.csv", index=False, float_format="%.10g")
    cutoffs["formal"] = cuts
    (out / "resolved.json").write_text(json.dumps(cutoffs, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--draws", type=int, default=N_NULL)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--offline", action="store_true")
    args = p.parse_args()
    process(args.cache, args.out, args.offline, args.draws, args.workers)


if __name__ == "__main__":
    main()
