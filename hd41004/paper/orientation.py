"""How does excluding near-face-on configurations change a period contrast?

Use the same importance draws as in blend_trials.py for *observed* positions.
Truncations are a diagnostic, not adopted orientation priors. The folded
inclination in degrees is the distance in [0, 90] degrees to a face-on pole.
"""
import numpy as np
from scipy.special import logsumexp
from observations import b, OUT
from predict import PERIODS, SEEDS, observed
from scan_bias import designs
from blend_trials import SIZES, template_bank
from gaia_fit import column_quantiles

CUTS = (0, 5, 10, 20, 30)


def summaries():
    d = observed()
    y = np.stack([d["gaia"], d["empirical"]])
    models = dict(designs(d))
    rows = []
    for p in PERIODS:
        pieces = [template_bank(d, p, j, geometry=True) for j in SEEDS]
        s, w, angle, alpha = [np.concatenate(v) for v in zip(*pieces)]
        for basis in SIZES:
            X = models[basis]
            Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
            z = s @ Q
            for name, V in zip(("released", "corrected"), y @ Q):
                # Opposite nodes have the same inclination and angular axis.
                sq = np.stack([np.sum(t * t, axis=1) / (V @ V) for t in (V - z, V + z)])
                loglike = -(len(V) / 2.0) * np.log(sq) + np.log(w)
                for minimum in CUTS:
                    ix = angle >= minimum
                    lw = loglike[:, ix]
                    norm = logsumexp(lw)
                    wn = np.exp(lw - norm)
                    weights = wn.sum(axis=0)
                    angles = angle[ix]
                    limits = column_quantiles(
                        np.stack([angles, alpha[ix]], axis=1), weights, (0.16, 0.5, 0.84)
                    )
                    rows.append(
                        dict(
                            P=p,
                            basis=basis,
                            method=name,
                            minimum_angle=minimum,
                            lnR=norm - np.log(2 * len(w) * np.cos(np.radians(minimum))),
                            ess=1.0 / (wn ** 2).sum(),
                            posterior_below10=weights[angles < 10].sum(),
                            posterior_below20=weights[angles < 20].sum(),
                            angle16=limits[0, 0],
                            angle50=limits[1, 0],
                            angle84=limits[2, 0],
                            alpha16=limits[0, 1],
                            alpha50=limits[1, 1],
                            alpha84=limits[2, 1],
                        )
                    )
    return rows


if __name__ == "__main__":
    tab = summaries()
    b.write_table(OUT / "orientation.tsv", tab)
    for u, v in zip(*np.split(np.asarray(tab, dtype=object), 2)):
        print(
            u["basis"],
            u["method"],
            u["minimum_angle"],
            "delta",
            round(u["lnR"] - v["lnR"], 3),
            "median 963 alpha",
            round(v["alpha50"], 3),
        )
