"""Check known SLB5 and SLB6 pulses on unbinned TESS data.

Use the published ephemerides adopted for the pilot. This direct sign check
is not a blind detection or a false-alarm probability. Epochs need at least
four inner and eight baseline measurements. No formal errors are assumed.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

# Nominal conjunction ephemerides in BTJD, days, and full hours, respectively.
CONTROLS = {
    "SLB5": ("5213080743808714112", 2762.4076664179747, 79.60310539083486, 4.78398),
    "SLB6": ("4763604543604790272", 2365.452391301306, 21.70529533220768, 5.79788),
}


def events(folder):
    rows = []
    for label, (sid, t0, period, duration) in CONTROLS.items():
        d = pd.read_csv(folder / f"{sid}.csv.gz")
        phase = ((d.t - t0 + period / 2) % period - period / 2) * 24
        epoch = np.rint((d.t - t0) / period).astype(int)
        half = duration / 2
        for k in sorted(epoch.unique()):
            inner = (epoch == k) & (phase.abs() < 0.9 * half)
            ref = (epoch == k) & (phase.abs() > 1.3 * half) & (phase.abs() < 3.0 * half)
            if inner.sum() < 4 or ref.sum() < 8:
                continue
            ratio = d.flux[inner].median() / d.flux[ref].median()
            rows.append(
                {
                    "name": label,
                    "source_id": sid,
                    "cycle": k,
                    "btjd": t0 + k * period,
                    "sectors": ",".join(
                        map(str, sorted(d.sector[inner | ref].unique()))
                    ),
                    "n_in": inner.sum(),
                    "n_base": ref.sum(),
                    "delta_ppm": (ratio - 1) * 1e6,
                }
            )
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("lightcurves", type=Path)
    p.add_argument("--out", type=Path, default=Path("control_events.csv"))
    a = p.parse_args()
    df = events(a.lightcurves)
    if df.empty:
        raise SystemExit("No covered control epochs")
    a.out.parent.mkdir(exist_ok=True, parents=True)
    df.to_csv(a.out, index=False)
    for label, g in df.groupby("name"):
        print(
            label,
            "positive",
            int((g.delta_ppm > 0).sum()),
            "of",
            len(g),
            "median ppm",
            round(g.delta_ppm.median(), 2),
            "scaled MAD ppm",
            round(mad(g.delta_ppm, scale="normal"), 2),
        )


if __name__ == "__main__":
    main()
