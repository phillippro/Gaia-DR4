"""Where do true orbits go? Rates resolved by rejection step and observing schedule."""
import argparse
from pathlib import Path

import numpy as np

from audit import OUTPUT, GROUPS, checked, BANDS, write, require

PROFILE = (
    ("target", "synthetic"),
    ("field", "synthetic"),
    ("hip", "synthetic"),
    ("hip", "residual"),
    ("field", "residual"),
    ("target", "residual"),
)
DEST = ("triage", "other_rejection", "warn4", "warn_other", "outside_mass", *BANDS)


def classify(x):
    """Mutually exclusive first-loss steps. Detected bands use fitted quantities."""
    code = np.select(
        [~x.triage, ~x.admitted, x.flag4, ~x.zero, ~x.fit_mass],
        ["triage", "other_rejection", "warn4", "warn_other", "outside_mass"],
        default=x.fit_band.to_numpy(),
    )
    require(np.isin(code, DEST).all(), "Invalid stage label")
    require(np.array_equal(np.isin(code, BANDS), x.selected), "Incorrect treatment of mass cut")
    return code


def paired(a, rng, n=4096):
    x = a[["star", "donor_id", "sky", "true_band", "selected", "hit5", "area"]].copy()
    x["aligned"] = a.fit_band.eq(a.true_band) & a.selected
    x["accurate"] = a.hit5 & a.selected
    x = x[x.true_band.isin(["centre", "outer"])]
    # We average area-weighted rates within each band on each star. Give
    # the two rates for that star the same weight in the final contrast.
    events = ["selected", "accurate", "aligned"]
    for key in events:
        x[key] = x[key] * x.area
    w = x.groupby(["star", "donor_id", "sky", "true_band"])[events + ["area"]].sum()
    a = w.div(w.area, axis=0)[events].unstack().dropna()
    key = a.index.get_level_values("donor_id").to_numpy()
    sky = a.index.get_level_values("sky").to_numpy()
    ng, ind = np.unique(key, return_inverse=True)
    result = []
    for outcome in events:
        centre = a[outcome]["centre"].to_numpy()
        far = a[outcome]["outer"].to_numpy()
        delta = centre - far
        k = len(ng)
        count = np.bincount(ind)
        total = np.bincount(ind, delta)
        # Resample schedules, not rows. The support for field simulations
        # is especially clustered, so report the number of schedules too.
        estimates = []
        for j in range(0, n, 256):
            z = rng.multinomial(k, np.full(k, 1.0 / k), size=min(n - j, 256))
            estimates.append((z @ total) / (z @ count))
        lo, hi = np.quantile(np.concatenate(estimates), [0.025, 0.975])
        leave = [delta[sky != i].mean() for i in np.unique(sky)]
        result.append(
            dict(
                event=outcome,
                stars=len(a),
                donors=k,
                centre=centre.mean(),
                outer=far.mean(),
                difference=delta.mean(),
                lo=lo,
                hi=hi,
                omit_min=min(leave),
                omit_max=max(leave),
                resamples=n,
            )
        )
    return result


def decomposition(x):
    w = x.area.to_numpy()
    status = classify(x)
    y = dict(
        trials=len(x),
        stars=x.star.nunique(),
        donors=x.donor_id.nunique(),
        accepted=int(x.admitted.sum()),
        selected=int(x.selected.sum()),
        hits=int((x.selected & x.hit5).sum()),
        matched=int((x.selected & x.fit_band.eq(x.true_band)).sum()),
        accepted_rate=np.average(x.admitted, weights=w),
        selected_rate=np.average(x.selected, weights=w),
        hit_rate=np.average(x.selected & x.hit5, weights=w),
        matched_rate=np.average(x.selected & x.fit_band.eq(x.true_band), weights=w),
    )
    for k in DEST:
        y[k] = int((status == k).sum())
        y[k + "_rate"] = np.average(status == k, weights=w)
    require(np.isclose(sum(y[k + "_rate"] for k in DEST), 1.0), "Outcomes are incomplete")
    return y


def run(out):
    rows = []
    comparisons = []
    previous = None
    for j, (tag, noise) in enumerate(PROFILE):
        if tag != previous:
            a = checked(tag)
            previous = tag
        d = a[a.true_mass & a.noise.eq(noise)]
        for i, g in enumerate(GROUPS):
            w = d[d.group.eq(g)]
            for b in ["centre", "outer"]:
                z = w[w.true_band.eq(b)]
                r = decomposition(z)
                rows.append(dict(design=tag, noise=noise, group=g, band=b, **r))
                if g == "high":
                    print(
                        tag,
                        noise,
                        g,
                        b,
                        r["trials"],
                        "admitted",
                        r["accepted"],
                        "selected",
                        r["selected"],
                        "same band",
                        r["matched"],
                        flush=True,
                    )
            for s in paired(w, np.random.default_rng([261223017, j, i])):
                comparisons.append(dict(design=tag, noise=noise, group=g, **s))
    write(rows, "loss_steps", out)
    write(comparisons, "paired_rates", out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=OUTPUT)
    run(cli.parse_args().out)
