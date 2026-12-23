"""Correlated UV and Tianyu design. Integrate over unknown eclipsed fraction.
Noise in separate visits is independent conditional on each posterior row.
The source geometry and extra component are considered stable between visits.
"""

from uv_origin import test
from hst import RAD, TAGS, data, out, SETUP
from tianyu.simulate import load, Event, experiment
from scipy.ndimage import gaussian_filter
import numpy as np
import pandas as pd


def grid(tag, model, amplitude, sigma, step, mode):
    obs = data(tag, mode == "fixedR").iloc[model.index]
    assert np.allclose(obs.P, model.P, rtol=0, atol=1.0e-9)
    eta = (np.arange(128) + 0.5) / 128
    weight = (
        np.ones(len(obs))
        if mode == "posterior"
        else np.exp(-0.5 * ((obs.R_earth.values - RAD[TAGS.index(tag)]) / 0.018) ** 2)
    )
    weights = np.repeat(weight, len(eta))
    x = []
    for b in SETUP:
        x.append(
            (
                obs[b + "_depth"].values[:, None]
                + (obs[b + "_extra"] / obs[b + "_total"]).values[:, None] * eta
            ).ravel()
        )
    x.append(np.repeat(amplitude, len(eta)))
    # Cloud-in-cell assignment along all axes to reduce binning sensitivity.
    origin = np.array([-0.16, -0.16, -300])
    shape = np.ceil((np.array([1.16, 1.16, 2300]) - origin) / step).astype(int)
    u = (np.vstack(x).T - origin) / step
    j = np.floor(u).astype(int)
    assert (j >= 0).all() and (j + 1 < shape).all()
    dz = u - j
    counts = np.zeros(shape)
    for bits in np.ndindex(2, 2, 2):
        v = weights * np.where(bits, dz, 1 - dz).prod(1)
        np.add.at(counts, tuple((j + bits).T), v)
    return counts


def smooth(counts, errors, sigma, step):
    counts = counts.copy()
    gaussian_filter(
        counts,
        np.array([*errors, sigma]) / step,
        output=counts,
        mode="constant",
        truncate=9,
    )
    return counts / counts.sum()


def run():
    md = [load(t) for t in TAGS]
    tb = pd.read_csv(out / "front.csv")
    events = [
        Event(r, md) for r in tb.query("priority in ['pulse_only','full']").itertuples()
    ]
    rows = []
    for name, ev in [("seven", events), ("late", events[3:])]:
        all_signals = experiment(ev, None, 100, 50)
        for mode in ("fixedR", "posterior"):
            a, b, s = all_signals[mode]
            for step in [
                np.array([0.010, 0.008, 40.0]),
                np.array([0.006, 0.005, 24.0]),
            ]:
                counts = [
                    grid(t, m, amp, s, step, mode)
                    for t, m, amp in zip(TAGS, md, [a, b])
                ]
                for (nf, nn), errors in [
                    ((2, 2), [0.0190, 0.0145]),
                    ((3, 3), [0.0165, 0.0126]),
                    ((2, 3), [0.0190, 0.0126]),
                    ((3, 2), [0.0165, 0.0145]),
                    ((6, 3), [0.0165 / np.sqrt(2), 0.0126]),
                    ((3, 6), [0.0165, 0.0126 / np.sqrt(2)]),
                    ((6, 6), np.array([0.0165, 0.0126]) / np.sqrt(2)),
                ]:
                    p, q = (smooth(c, errors, s, step) for c in counts)
                    for band, ax in [("F150LP", 1), ("F225W", 0), ("both", None)]:
                        if nf != nn and band != "both":
                            continue
                        x, y = (p.sum(ax), q.sum(ax)) if ax is not None else (p, q)
                        take = (x + y) > 1e-19
                        assert (x + y)[~take].sum() < 1e-11
                        row = dict(
                            mode=mode,
                            schedule=name,
                            band=band,
                            n_F150LP=(nf if band != "F225W" else 0),
                            n_F225W=(nn if band != "F150LP" else 0),
                            amp_step=step[2],
                            sigma_amp=s,
                            **test(x[take], y[take]),
                        )
                        rows.append(row)
                    del p, q, x, y
                del counts
    res = pd.DataFrame(rows)
    res.to_csv(out / "combined.csv", index=False, float_format="%.9g")
    print(res.round(4).to_string(index=False))


if __name__ == "__main__":
    run()
