"""Leave the target out entirely and repeat the procedure on nearby stars.

The absolute trial amplitude scale is the target's scale. No mass inference
is made for the control. Stars share reference measurements, and are not an
independent set of trials for a false-alarm probability.
"""
import numpy as np
import pandas as pd

from catalog import table
from epochs import design, read_file, select
from fields import controls, field_batches, nearest
from followup import B16, DENIS, WIDE
from long_checks import J05, J19
from robust import fit_band
from search import Scan

ADJACENT = {"1510": WIDE, "1633": B16, "2200": DENIS, "0525": J05, "1927": J19}


def compare(root, out, meta, keys=None):
    trials = table(out, "control_tests")
    probability, stats = [], []
    for key, sid in ADJACENT.items():
        if keys and key not in keys:
            continue
        t = meta[meta.source_id == sid].iloc[0]
        d = pd.concat([read_file(root / (path + ".csv"))[0] for path in field_batches(root, key)])
        original = trials[(trials.source_id == sid) & (trials.variant == "field subtracted")].iloc[
            0
        ]
        if sid == DENIS:
            params = table(out, "catalog_checks").set_index("source_id").loc[sid]
            orbit = (params.refit_period_d, params.refit_ecc, params.refit_tp)
        else:
            orbit = (original.day, 0.0, 0.0)
        pool = {}
        for r in controls(root, key).itertuples():
            s, status = select(d[d.source_id == r.source_id].sort_values("day"), 2)
            if status != "single":
                continue
            c = Scan(s, design(s), build=False)
            pool[r.source_id] = (s, c.z * c.sigma)
        local = []
        for target, (v, _) in pool.items():
            items = []
            for ref, (w, z) in pool.items():
                if target == ref:
                    continue
                i, j = nearest(v, w)
                f = np.full(len(v), np.nan)
                f[i] = z[j]
                items.append(f)
            a = np.asarray(items)
            n = np.isfinite(a).sum(axis=0)
            mask = n >= 5
            if mask.sum() < 20 or np.ptp(v.loc[mask, "day"].to_numpy()) < 900:
                continue
            m = np.nanmedian(a[:, mask], axis=0)
            err = 1.2533 * 1.4826 * np.nanmedian(abs(a[:, mask] - m), axis=0) / np.sqrt(n[mask])
            b = v.loc[mask].copy()
            b["y"] -= m
            b["sigma"] = np.hypot(b.sigma, err)
            if sid in (J05, J19):
                s = Scan(
                    b,
                    design(b),
                    low=300.0,
                    high=min(900.0, 0.5 * np.ptp(b.day.to_numpy())),
                    oversample=20,
                )
                j = int(s.stat.argmax())
                best = s.stat[j]
            else:
                s = Scan(b, design(b))
                if sid == DENIS:
                    j = int(s.stat.argmax())
                    best = s.stat[j]
                else:
                    _, j, best = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
            fit = s.fixed(*orbit)
            local.append(
                dict(
                    field=key,
                    source_id=target,
                    target_id=sid,
                    n=len(b),
                    trial_day=orbit[0],
                    fixed_score=fit["score"],
                    fixed_mas=fit["alpha_mas"],
                    grid_day=s.period[j],
                    grid_score=best,
                )
            )
        frame = pd.DataFrame(local)
        probability.append(
            dict(
                field=key,
                name=t["name"],
                source_id=sid,
                n_reference=len(local),
                trial_day=orbit[0],
                target_fixed_score=original.score,
                control_fixed_max=frame.fixed_score.max(),
                control_grid_max=frame.grid_score.max(),
                fixed_at_least=int((frame.fixed_score >= original.score).sum()),
                grid_at_least=int((frame.grid_score >= original.score).sum()),
            )
        )
        stats.extend(local)
        print("Reference trials", probability[-1], flush=True)
    pd.DataFrame(stats).to_csv(out / "negative_controls.csv", index=False, float_format="%.10g")
    pd.DataFrame(probability).to_csv(
        out / "negative_summary.csv", index=False, float_format="%.10g"
    )
