"""Unbinned event contrasts. Run python event_check.py DIR_WITH_CSV_GZ --out OUTPUT_DIR.

Snapshot templates are the two extrema returned by the NSS search for these
sources. Each row gives (period_days, BTJD, full_duration_hours). Comparisons
are post-selection checks; they cannot be interpreted as discovery p-values.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

WINDOWS = {
    "5583084926455785728": {
        "up": (16.618633112479685, 954.1710250349697, 3.251907228848612),
        "down": (16.615114124810336, 937.5902062220586, 3.3654144256535616),
    },
    "3156808526000111488": {
        "up": (1438.5111199450187, 1061.5427022539923, 7.422388690928123),
        "down": (1441.4310151934621, 1074.2080577844254, 9.702699063632654),
    },
}


def events(sid, lc, model, p, t0, dh):
    for sector, d in lc.groupby("sector"):
        t = d.t.to_numpy()
        f = d.flux.to_numpy()
        for n in np.unique(np.rint((t - t0) / p).astype(int)):
            tc = t0 + n * p
            u = (t - tc) * 24 / dh
            inside = abs(u) < 0.5
            left = (u < -0.65) & (u >= -1.8)
            right = (u > 0.65) & (u <= 1.8)
            outer = left | right
            if not inside.any():
                continue
            if not outer.any():
                continue
            # A fixed centroid mask tests sensitivity to single-cadence pointing excursions.
            offx = d.cx[outer].median()
            offy = d.cy[outer].median()
            dr = np.hypot(d.cx.to_numpy() - offx, d.cy.to_numpy() - offy)
            good = dr < 0.05
            row = {
                "source_id": sid,
                "model": model,
                "sector": sector,
                "cycle": n,
                "P": p,
                "t0": t0,
                "dh": dh,
                "tc": tc,
                "first_h": (t.min() - tc) * 24,
                "last_h": (t.max() - tc) * 24,
                "n_on": inside.sum(),
                "n_left": left.sum(),
                "n_right": right.sum(),
                "dilution": d.dilution.median(),
                "fmin": f[inside].min(),
                "fmax": f[inside].max(),
                "dr_max_pix": dr[inside].max(),
                "dr_med_pix": np.hypot(
                    d.cx[inside].median() - offx, d.cy[inside].median() - offy
                ),
                "delta_bkg": d.bkg[inside].median() - d.bkg[outer].median(),
                "n_bad": (inside & ~good).sum(),
                "median_ppm": 1e6 * (np.median(f[inside]) - np.median(f[outer])),
                "mean_ppm": 1e6 * (np.mean(f[inside]) - np.mean(f[outer])),
            }
            # Fit a linear baseline to both sidebands with the event interval masked.
            on = inside & good
            off = outer & good
            if min((left & good).sum(), (right & good).sum()) >= 3 and on.sum() >= 3:
                X = np.stack([np.ones(len(t)), u], axis=1)
                beta = np.linalg.lstsq(X[off], f[off], rcond=None)[0]
                res = f - X @ beta
                a = X[on].mean(axis=0)
                sigma = np.std(res[off], ddof=2) * np.sqrt(
                    1 / on.sum() + a @ np.linalg.inv(X[off].T @ X[off]) @ a
                )
                row.update(
                    local_ppm=1e6 * res[on].mean(),
                    local_med_ppm=1e6 * np.median(res[on]),
                    white_err_ppm=1e6 * sigma,
                )
            yield row


def main():
    arg = argparse.ArgumentParser()
    arg.add_argument("lc", type=Path)
    arg.add_argument("--out", type=Path, default=Path("."))
    a = arg.parse_args()
    rows = []
    for sid, models in WINDOWS.items():
        data = pd.read_csv(a.lc / f"{sid}.csv.gz")
        for model, params in models.items():
            rows.extend(events(sid, data, model, *params))
    events_df = pd.DataFrame(rows)
    a.out.mkdir(exist_ok=True, parents=True)
    events_df.to_csv(a.out / "event_check.csv", index=False, float_format="%.10g")
    summary = []
    for (sid, model), q in events_df.groupby(["source_id", "model"]):
        print(sid, model, len(q), "windows", sum(q.median_ppm > 0), "positive medians")
        s = q.dropna(subset=["local_ppm"])
        rec = {
            "source_id": sid,
            "model": model,
            "n_windows": len(q),
            "n_two_sided": len(s),
            "n_positive": int((s.local_ppm > 0).sum()),
        }
        summary.append(rec)
        if len(s):
            mu = np.average(s.local_ppm, weights=s.white_err_ppm**-2)
            se = 1 / np.sqrt(np.sum(s.white_err_ppm**-2))
            rec.update(
                white_mean_ppm=mu,
                white_se_ppm=se,
                median_event_ppm=s.local_ppm.median(),
            )
            if s.sector.nunique() >= 2:
                # Resample whole sectors so events within a sector stay together.
                blocks = [v.local_ppm.to_numpy() for _, v in s.groupby("sector")]
                rng = np.random.default_rng(20261223)
                ix = rng.integers(0, len(blocks), size=(20000, len(blocks)))
                boot = np.array(
                    [np.median(np.concatenate([blocks[k] for k in row])) for row in ix]
                )
                lower, upper = np.quantile(boot, [0.16, 0.84])
                loo = [
                    s.loc[s.sector != k, "local_ppm"].median()
                    for k in s.sector.unique()
                ]
                rec.update(
                    boot16_ppm=lower,
                    boot84_ppm=upper,
                    loo_sector_min_ppm=min(loo),
                    loo_sector_max_ppm=max(loo),
                )
            print(
                "Two-sided baseline",
                len(s),
                "events, positive",
                sum(s.local_ppm > 0),
                "ppm +/- nominal white-noise error",
                round(mu),
                round(se),
            )

    pd.DataFrame(summary).to_csv(
        a.out / "event_summary.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    main()
