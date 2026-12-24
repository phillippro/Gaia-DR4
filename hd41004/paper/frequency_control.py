"""Compare the two RV periods after fitting a common catalogue-frequency term.

This is a sensitivity analysis at a frequency identified using overlapping
observations. Every design is applied to the data and to the orbital draws.
"""
import numpy as np
from angle_test import columns, circle, PROJECTIONS
from observations import b, OUT, read
from predict import design, observed, PERIODS, SEEDS
from blend_trials import integrate, template_bank
from scan_bias import split, residuals
from gaia_fit import rms


def models(d):
    x = design(d)
    base = x[:, :8]
    target = read("scan_catalogue.tsv")[0]
    track = read("pair_target.tsv")[0]
    pair = {k: float(track[k]) for k in ("east_mas", "north_mas", "east_rate", "north_rate")}
    wave = circle(d, float(target["astro_circ_freq"]))[0]
    yield "base", base
    yield "harmonic3", x
    yield "catalogue_frequency", np.c_[base, wave]
    for name, vals in columns(d, pair).items():
        yield name, np.c_[base, vals]


def run():
    d = observed()
    simulated = read("blend_shifts.tsv")
    np.testing.assert_array_equal([r["transit_id"] for r in simulated], d["transit_id"])
    y = np.stack(
        [d["gaia"], d["empirical"]]
        + [np.array([float(r["central_" + k]) for r in simulated]) for k in PROJECTIONS[2:]]
    )
    banks = {}
    for p in PERIODS:
        parts = [template_bank(d, p, s) for s in SEEDS]
        banks[p] = [np.concatenate(pieces) for pieces in zip(*parts)]
    tab = []
    for model, X in models(d):
        Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
        values = []
        counts = []
        for p in PERIODS:
            s, w = banks[p]
            ln, ess = integrate(y @ Q, s @ Q, w)
            values.append(ln)
            counts.append(ess)
        held, _ = residuals(X, y.T, split(d, "group"))
        for i, key in enumerate(PROJECTIONS):
            row = dict(
                basis=model,
                columns=X.shape[1],
                response=key,
                reference_held_rms=rms(held[:, i]),
                lnR821=values[0][i],
                lnR963=values[1][i],
                delta=values[0][i] - values[1][i],
                min_ess=min(c[i] for c in counts),
            )
            tab.append(row)
        print(
            model,
            "821 minus 963",
            np.round(values[0] - values[1], 3),
            "released withheld",
            round(rms(held[:, 0]), 3),
            flush=True,
        )
    b.write_table(OUT / "frequency_control.tsv", tab)


if __name__ == "__main__":
    run()
