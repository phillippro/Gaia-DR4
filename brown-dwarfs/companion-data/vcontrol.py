"""Calibrate VISTA template comparisons on matched field stars and night sign flips.

This is a targeted diagnostic. Reference stars have passed plate clipping
and are not independent of one another. Their ranks are descriptive.
"""
from collections import defaultdict

import numpy as np

from inventory import FOCUS, read, save
from orbits import YR, xy
from queries import catalog
from vframes import parallax
from vtest import templates


def compare(obs, r, g, trial, weight="plate", gap=1, seed=12631):
    label, period, e, ph, model = trial
    bynight = defaultdict(list)
    for row in obs:
        bynight[int(row[0])].append(row)
    d = np.array([np.median(bynight[i], axis=0) for i in sorted(bynight)])
    mjd, x, y, ex, ey, snr = d.T
    a, b = float(g[r]["ra"]), float(g[r]["dec"])
    t, pf1, pf2 = parallax(mjd, a, b)
    yr = (t - t.mean()) / YR
    sig = np.r_[ex, ey] if weight == "plate" else np.ones(2 * len(x))
    one = np.ones_like(yr)
    zero = np.zeros_like(yr)
    design = np.column_stack(
        [np.r_[one, zero], np.r_[zero, one], np.r_[yr, zero], np.r_[zero, yr], np.r_[pf1, pf2]]
    )
    Q = np.linalg.qr(design / sig[:, None])[0]

    def remove(z):
        return z - Q @ (Q.T @ z)

    data = remove(np.r_[x, y] / sig)
    X, Y = xy(t, period, e, ph)
    A, F, B, G = [float(model[k]) for k in "AFBG"]
    pred = remove(np.r_[A * X + F * Y, B * X + G * Y] / sig)
    norm = np.linalg.norm(pred)
    u = pred / norm
    beta = u @ data
    rss = data @ data
    df = len(data) - 6
    sigma = np.sqrt((rss - beta ** 2) / df)
    # Per-night score and cluster wild test with location, drift and parallax re-fitted.
    group = np.r_[0, np.cumsum(np.diff(mjd) > gap + 0.1)]
    count = group[-1] + 1
    a = (data * u).reshape(2, -1).sum(axis=0)
    if count <= 14:
        signs = 2 * ((np.arange(2 ** count)[:, None] >> np.arange(count)) & 1) - 1
        add = 0
    else:
        signs = np.random.default_rng(seed).choice([-1, 1], size=(8191, count))
        add = 1
    # Use the unstudentized statistic. Projection of any refitted nuisance
    # component onto u is identically zero. Both coordinates get the same sign.
    sim = signs @ np.bincount(group, weights=a)
    tail = (np.sum(np.abs(sim) >= abs(beta) - 1.0e-10) + add) / (len(sim) + add)
    return dict(
        template=label,
        period_d=period,
        weight=weight,
        gap=gap,
        n=len(d),
        span_d=np.ptp(t),
        contrast=np.median(snr),
        rms=np.sqrt(np.mean((sig * data) ** 2)),
        scale=beta / norm,
        scale_se=sigma / norm,
        student=beta / sigma,
        score=beta,
        groups=count,
        flips=len(signs),
        wild=tail,
    )


def main():
    g = catalog()
    measured = read("results/vista_plates.csv")
    stars = read("results/vista_field.csv")
    out = []
    field = []
    omit = []
    for s in [FOCUS[2], FOCUS[5]]:
        for model in ["moffat", "gauss"]:
            plates = {
                r["dp_id"]: r
                for r in measured
                if r["source_id"] == s
                and r["role"] == "target"
                and r["band"] == "Ks"
                and r["profile"] == model
                and r["admit"] == "1"
            }

            def point(a, b):
                x, y = ("east", "north") if a is b else ("dx_loo", "dy_loo")
                return [
                    float(z)
                    for z in [a["mjd"], a[x], a[y], b["scatter_e"], b["scatter_n"], a["contrast"]]
                ]

            obs = [point(r, r) for r in plates.values()]
            controls = defaultdict(list)
            for star in stars:
                k = star["dp_id"]
                if k not in plates or star["profile"] != model:
                    continue
                controls[star["source_id"]].append(point(star, plates[k]))
            for trial in templates(s):
                choices = [
                    "joint short",
                    "joint one cycle",
                    "quadratic free",
                    "linear free",
                    "corrected relative",
                ]
                if trial[0] not in choices:
                    continue
                m = dict(target=s, profile=model)
                for gap in [0, 7, 30]:
                    for wt in ["plate", "equal"]:
                        check = compare(obs, s, g, trial, weight=wt, gap=gap)
                        stats = dict(controls=None, rank=None, matched=None, rank_matched=None)
                        if wt == "plate" and gap == 7:
                            matched = []
                            for obj, seq in controls.items():
                                if len({int(v[0]) for v in seq}) < 0.60 * check["n"]:
                                    continue
                                z = compare(seq, s, g, trial, weight=wt, gap=gap)
                                matched.append(z)
                                field.append(dict(**m, control=obj, **z))
                            close = [
                                r
                                for r in matched
                                if 1 / 3 <= r["contrast"] / check["contrast"] <= 3.0
                            ]

                            def rank(z):
                                return (
                                    (1 + sum(abs(r["student"]) >= abs(check["student"]) for r in z))
                                    / (1 + len(z))
                                    if z
                                    else None
                                )

                            stats = dict(
                                controls=len(matched),
                                rank=rank(matched),
                                matched=len(close),
                                rank_matched=rank(close),
                            )
                            for drop in sorted({int(v[0]) for v in obs}):
                                other = [v for v in obs if int(v[0]) != drop]
                                omit.append(
                                    dict(
                                        **m,
                                        omit=drop,
                                        **compare(other, s, g, trial, weight=wt, gap=gap)
                                    )
                                )
                        out.append(dict(**m, **check, **stats))
    save("results/vista_controls.csv", field)
    save("results/vista_check.csv", out)
    save("results/vista_omit.csv", omit)


if __name__ == "__main__":
    main()
