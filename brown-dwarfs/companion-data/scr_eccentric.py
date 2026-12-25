"""Full 13-shape SCR joint screen with identical clustered and Gaussian null draws."""
import numpy as np

from inventory import read, save
from orbits import projected
from scr_search import SEED, N, coefficients, maxima, period_grid, scan, setup, stress


def main():
    m, r = setup("joint")
    freq = period_grid(m.t)
    bank = [(0.0, 0.0)] + [(e, j / k) for e, k in [(0.3, 4), (0.6, 8)] for j in range(k)]
    combined = np.zeros((2, 1 + 2 * N))
    winners = []
    values = []
    for e, ph in bank:
        curve, null, groups = scan(m, r, freq, n=N, seed=SEED, ecc=e, phase=ph)
        combined = np.maximum(combined, null)
        if e == 0.0:
            # Episode-wise null vectors must exactly match the circular comparison.
            old = read("results/scr_null.csv")
            for j, stat in enumerate(["gain", "score"]):
                for k, method in enumerate(["normal", "grouped"]):
                    v = np.array([float(a[method + "_" + stat]) for a in old])
                    assert np.allclose(v, null[j, 1 + k * N : 1 + (k + 1) * N], rtol=1.0e-10)
        for j, key in enumerate(("gain", "score")):
            a = max(curve, key=lambda row: row[key])
            assert abs(a[key] - null[j, 0]) < 1.0e-5
            winners.append(a)
            b = coefficients(a, key)
            _, K = projected(b, np.array([0.0]), a["day"], e, ph, 249.6548904)
            values.append(dict(statistic=key, K=K, **a))
        print(
            "e, phase, period, gain",
            e,
            ph,
            round(winners[-1]["day"], 5),
            round(winners[-1]["score"], 4),
            flush=True,
        )
    out = maxima(m, r, winners, combined, groups)
    for a in out:
        a.update(nfreq=len(freq), shapes=len(bank), cells=len(bank) * len(freq))
        print(
            a["statistic"],
            a["noise"],
            a["day"],
            a["p"],
            a["axis_mas"],
            a["mass_if_dark"],
            flush=True,
        )
    assert np.all(combined[:, 1:] >= 0.0)
    save("results/scr_eccentric.csv", out)
    save("results/scr_ecc_shapes.csv", values)
    save(
        "results/scr_ecc_null.csv",
        [
            dict(
                draw=j + 1,
                normal_gain=combined[0, j + 1],
                normal_score=combined[1, j + 1],
                grouped_gain=combined[0, N + j + 1],
                grouped_score=combined[1, N + j + 1],
            )
            for j in range(N)
        ],
    )
    save("results/scr_ecc_stress.csv", stress(winners))


if __name__ == "__main__":
    main()
