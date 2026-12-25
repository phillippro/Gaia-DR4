"""Global trial correction and sensitivity across all target selections."""

import json

import numpy as np
import pandas as pd

import cool
import literature
import nearby
from physical import cap_trials, coefficients
from robust import fit_band
from search import dark_mass, tail
from survey import NOISE, calibrate, model


def merged(root, main, samples, shared, offline):
    near = nearby.select_sample(root, main, offline)
    xp = cool.collect(root, main, near[4], offline)
    yield "main", main, samples, shared
    for tag, tier, extra in [("near", "nearby", near), ("xp", "RP spectrum", xp)]:
        meta, _, _, _, series, group = nearby.load_selection(root, extra[4], extra[5], tag, tier)
        yield tag, meta, series, group
    known = set(main.source_id) | set(near[4].source_id) | set(xp[4].source_id)
    sheet = literature.collect(root, known, offline)
    meta, _, _, _, series, group = nearby.load_selection(
        root, sheet[2], sheet[3], "ucs", "literature"
    )
    yield "ucs", meta, series, group


def measure(root, out, main, samples, shared, offline, draws):
    trials = {"open": {}, "limited": {}}
    systems = {}
    rows = []
    total = ccd = 0
    for tag, meta, visits, groups in merged(root, main, samples, shared, offline):
        for t in meta.sort_values("source_id").itertuples():
            sid = t.source_id
            if sid not in visits:
                continue
            if sid in trials["open"]:
                raise ValueError("Duplicate search target")
            group = groups[sid]
            for source in (sid, t.companion_id):
                if systems.get(source, group[0]) != group[0]:
                    raise ValueError("Incompatible grouping for resolved companions")
                systems[source] = group[0]
            s = model(visits[sid])
            total += len(s.t)
            ccd += int(s.data.n.sum())
            mass = t.mass_for_sim_mj
            par = t.parallax_mas
            row = dict(
                source_id=sid,
                name=t.name,
                companion_id=t.companion_id,
                sample=tag,
                tier=t.tier,
                visits=len(s.t),
                ccd=s.data.n.sum(),
                parallax_mas=par,
                host_mj=mass,
                mass_basis=getattr(t, "mass_basis", "fiducial"),
                n_null=draws,
            )
            j = s.stat.argmax()
            trials["open"][sid] = calibrate(s, sid, group, draws, root / "null")
            row.update(open_day=s.period[j], open_score=s.stat[j], open_alpha_mas=s.alpha[j])
            if pd.notna(mass):
                limit, j, val = fit_band(s, mass, par)
                a = min(limit[j], s.alpha[j])
                trials["limited"][sid] = cap_trials(
                    s, sid, group, limit, coefficients(s), draws, root / "capped"
                )
                row.update(
                    limited_day=s.period[j],
                    limited_score=val,
                    limited_alpha_mas=a,
                    free_at_limited_mas=s.alpha[j],
                    at_cap=s.alpha[j] >= limit[j],
                    limited_mj=dark_mass(s.period[j], a, mass, par),
                )
            rows.append(row)
        print("Joint selection", tag, len(rows), flush=True)
    summary = dict(
        n_systems=len(set(systems.values())),
        sources=len(rows),
        transits=total,
        ccd=ccd,
        counts={k: len(v) for k, v in trials.items()},
        n_null=draws,
    )
    from family import paired

    for mode, tests in trials.items():
        for law in NOISE:
            samples = np.stack([x[law] for x in tests.values()])
            maximum = np.max(samples, axis=0)
            scores = np.array([r[mode + "_score"] for r in rows if r["source_id"] in tests])
            assert list(tests) == [r["source_id"] for r in rows if r["source_id"] in tests]
            _, adjusted, _ = paired(scores, samples)
            ranked = dict(zip(tests, adjusted))
            key = mode + "_" + law
            summary[key + "_99"] = float(np.quantile(maximum, 0.99, method="higher"))
            for row in rows:
                sid = row["source_id"]
                if sid in tests:
                    score = row[mode + "_score"]
                    row[key + "_source"] = tail(tests[sid][law], score)
                    row[key + "_all"] = tail(maximum, score)
                    row[key + "_rank_all"] = ranked[sid]
    data = pd.DataFrame(rows).sort_values("limited_score", ascending=False, na_position="last")
    data.to_csv(out / "combined.csv", index=False, float_format="%.10g")
    (out / "combined.json").write_text(json.dumps(summary, indent=2) + "\n")


def long_sample(root, out, main, samples, shared, offline, draws, wide=False):
    from catalog import orbit_table, table
    from extended import longer

    keep = ["source_id", "name", "tier", "mass_for_sim_mj", "parallax_mas"]
    sources = []
    series, groups = {}, {}
    cats = [orbit_table(root)]
    for tag, meta, visits, part in merged(root, main, samples, shared, offline):
        sources.append(meta[keep])
        if series.keys() & visits.keys():
            raise ValueError("Duplicate source")
        series.update(visits)
        groups.update(part)
        if tag != "main":
            for suffix in ("_orbits", "_multiple"):
                a = table(root, tag + suffix)
                if len(a):
                    cats.append(a.set_index("source_id"))
    cols = ["period", "eccentricity", "t_periastron", "solution_type"]
    catalog = (
        pd.concat([t[cols] for t in cats]).reset_index().sort_values(["source_id", "solution_type"])
    )
    catalog = catalog.drop_duplicates("source_id").set_index("source_id")
    allmeta = pd.concat(sources, ignore_index=True)
    filename = "one_cycle.csv" if wide else "combined_longer.csv"
    longer(allmeta, series, groups, catalog, out, draws, filename=filename, full_span=wide)


def sensitivity(root, out, main, samples, shared, offline, n=256):
    """Use the same whole-survey thresholds for all stars and mass scales."""
    from population import single

    thresholds = json.loads((out / "combined.json").read_text())
    cuts = {
        law: tuple(thresholds[f"{mode}_{law}_99"] for mode in ["open", "limited"]) for law in NOISE
    }
    cache = root / "coarse"
    cache.mkdir(exist_ok=True, parents=True)
    cells = []
    for tag, meta, visits, groups in merged(root, main, samples, shared, offline):
        for r in meta.itertuples():
            sid = r.source_id
            if sid not in visits or not np.isfinite(r.mass_for_sim_mj):
                continue
            test = single(r, model(visits[sid]), groups[sid], n, cuts, cache)
            cells.append(test.assign(sample=tag))
            print("Unified recovery", len(cells), r.name, flush=True)
    data = pd.concat(cells, ignore_index=True)
    if data.source_id.nunique() != thresholds["counts"]["limited"]:
        raise ValueError("Incomplete joint sensitivity grid")
    data.to_csv(out / "combined_recovery.csv", index=False, float_format="%.10g")
    active = data[data.within_cap].copy()
    med = active.groupby(["noise", "period_d", "moon_mj"], as_index=False).agg(
        targets=("source_id", "nunique"),
        trials=("n", "sum"),
        recovered=("capped_correct", "sum"),
        best_fraction=("capped_fraction", "max"),
        median_fraction=("capped_fraction", "median"),
        above_half=("capped_fraction", lambda x: int((x >= 0.50).sum())),
        above_90=("capped_fraction", lambda x: int((x >= 0.90).sum())),
    )
    med["mean_fraction"] = med.recovered / med.trials
    med.to_csv(out / "combined_sensitivity.csv", index=False, float_format="%.10g")
