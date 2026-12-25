"""Stress tests for the two large longer-period peaks, and their primaries."""
import numpy as np
import pandas as pd

from download import epochs, get
from epochs import blocks, design, read_file, select
from followup import blocked_prediction, differential, eccentric_refit
from search import Scan, dark_mass, tail, wave
from survey import NOISE, draw

J05, J19, J00 = "4649547258951535232", "6659099681507716736", "4992141475709008128"
HOSTS = ["4649547357748828672", "6659099681505711232", "4992138830007506048"]


def short_residual(d, period, sid, shared, draws):
    s = Scan(d, np.column_stack([design(d), wave(d, period)]))
    j = s.stat.argmax()
    r = s.refine(j)
    result = dict(short_d=r["day"], short_alpha_mas=r["alpha_mas"], short_score=r["grid_score"])
    for kind in NOISE:
        a = draw(s, sid, shared, kind, draws, stage=112)
        result[kind + "_short_fap"] = tail(s.maxima(a), r["grid_score"])
    return result


def scan_long(d, x=None, sigma=None):
    return Scan(
        d,
        design(d) if x is None else x,
        sigma=sigma,
        low=300.0,
        high=min(900.0, np.ptp(d.day.to_numpy()) / 2),
        oversample=60,
    )


def long_checks(root, out, meta, samples, shared, offline, draws=9999):
    import json

    files = [get(root, "hosts_long", epochs(HOSTS), offline, HOSTS)]
    (out / "hosts_provenance.json").write_text(json.dumps(files, indent=2) + "\n")
    refs = read_file(root / "hosts_long.csv")[0]
    report, variants, deletion, profiles = [], [], [], []
    for sid, other in zip((J05, J19, J00), HOSTS):
        t = meta.loc[meta.source_id == sid].iloc[0]
        assert t.companion_id == other
        d = samples[sid][0]
        ref, quality = select(refs.loc[refs.source_id == other], 2)
        base = scan_long(d)
        best = base.refine(base.stat.argmax())
        period = best["day"]
        amplitude = best["alpha_mas"]
        fit = {k: v for k, v in best.items() if not k.startswith("grid")}
        after = short_residual(d, period, sid, shared[sid], draws)
        common = dict(source_id=sid, name=t["name"])
        row = dict(
            **common,
            **fit,
            **after,
            reference_id=other,
            reference_choice=quality,
            host_plx=t.parallax_other,
            declination=t.dec,
        )
        for mass in (13, 25, 50, 75):
            row[f"dark_for_{mass}_mj"] = dark_mass(period, amplitude, mass, t.parallax_other)
        # Local shape check. Different guesses for T0 avoid singular e=0.
        trials = [
            eccentric_refit(d, 2, (period, 0.2, phase * period)) for phase in (0.0, 0.25, 0.5, 0.75)
        ]
        row.update(min(trials, key=lambda f: f["refit_rms_mas"]))
        grid = blocks(base.t)
        theta = np.arctan2(d.u, d.v)
        harm = np.column_stack([design(d, harmonics=True), np.sin(5 * theta), np.cos(5 * theta)])
        known = d.assign(y=d.y - t.parallax_other * d.pf)
        alt = [
            ("quadratic", d, design(d)),
            ("linear", d, design(d, 1)),
            ("cubic", d, design(d, 3)),
            ("scan harmonic 3", d, design(d, harmonics=True)),
            ("scan harmonics 3 and 5", d, harm),
            ("fixed companion parallax", known, np.delete(design(d), 4, axis=1)),
            ("equal weights", d.assign(sigma=d.sigma.median()), design(d)),
            ("no colour", d, design(d, colour=False)),
        ]
        if quality in ("mixed", "single"):
            joint, x = differential(d, ref)
            alt.append(("primary", ref, design(ref)))
            if len(joint) > 20 and np.ptp(joint.day.to_numpy()) > 900:
                alt.append(("matched difference", joint, x))
        for name, data, matrix in alt:
            s = scan_long(data, matrix)
            v = s.fixed(period)
            if name == "fixed companion parallax":
                v["parallax_fit"] = t.parallax_other
            b = s.refine(s.stat.argmax())
            variants.append(
                dict(
                    **common,
                    variant=name,
                    n=len(data),
                    **v,
                    best_day=b["day"],
                    best_mas=b["alpha_mas"],
                    best_score=b["score"],
                    rms_null=s.rms,
                )
            )
            if name in ("quadratic", "linear", "fixed companion parallax"):
                profiles.extend(
                    dict(**common, variant=name, period_d=p, score=stat, alpha_mas=a)
                    for p, stat, a in zip(s.period, s.stat, s.alpha)
                )
        dropped = []
        for k in np.unique(grid):
            cut = d.loc[grid != k]
            s = scan_long(cut)
            fit = s.fixed(period)
            b = s.refine(s.stat.argmax())
            dropped.append(
                dict(
                    **common,
                    group_id=k,
                    removed=(grid == k).sum(),
                    day0=d.day[grid == k].min(),
                    score=fit["score"],
                    alpha_mas=fit["alpha_mas"],
                    best_period_d=b["day"],
                    best_score=b["score"],
                )
            )
        deletion.extend(dropped)
        row.update(
            worst_deletion_score=min(x["score"] for x in dropped),
            min_day_deleted=min(x["best_period_d"] for x in dropped),
            max_day_deleted=max(x["best_period_d"] for x in dropped),
            block_cv_gain=sum(x["gain"] for x in blocked_prediction(d, period)),
            year_cv_gain=sum(x["gain"] for x in blocked_prediction(d, period, True)),
        )
        report.append(row)
        print("Long", t["name"], period, row["alpha_mas"], row["wild_short_fap"], flush=True)
    for name, data in [
        ("checks", report),
        ("variants", variants),
        ("delete", deletion),
        ("profiles", profiles),
    ]:
        pd.DataFrame(data).to_csv(out / f"long_{name}.csv", index=False, float_format="%.10g")
