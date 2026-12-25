"""Repeat the whole eccentric screen after changing the B data or grouping."""
import numpy as np

from inventory import save
from orbits import calc_mass
from scr_audit import ccd, signal, special
from scr_search import HOST, PLX, coefficients, period_grid, scan, trials

N = 999
SEED = 184563580


def draws(m, r, seed):
    z, n = trials(m, r, N, seed)
    # Alternative groups split only when no observation occurred for seven days.
    g = np.cumsum(np.r_[0, np.diff(m.t[: m.ng]) > 7.0])
    gmax = g.max() + 1
    keys = [x["date"] if x["mode"] == "published" else x["mode"] for x in m.im]
    im = np.unique(keys, return_inverse=True)[1]
    groups = np.r_[g, gmax + im, gmax + im]
    rng = np.random.default_rng(seed + 1)
    signs = rng.choice([-1.0, 1.0], size=(groups.max() + 1, N))[groups]
    return np.column_stack([z, r["z"][:, None] * signs]), [0, n, int(groups.max() + 1)]


def repeat(label, meta, i):
    m, r = special(label, meta)
    seed = SEED + 5 * i
    mat, group = draws(m, r, seed)
    freq = period_grid(m.t)
    peak = np.zeros(mat.shape[1])
    p0, e0, ph0, c0 = signal()
    bank = [(0.0, 0.0)] + [(e, j / k) for e, k in [(0.3, 4), (0.6, 8)] for j in range(k)]
    fixed = m.fit(r["theta"], offset=m.fixed(p0, e0, ph0, c0))
    assert fixed["ok"]
    best = None
    shape_score = np.nan
    for e, ph in bank:
        curve, z, _ = scan(m, r, freq, ecc=e, phase=ph, draws=(mat, group))
        row = max(curve, key=lambda a: a["score"])
        peak = np.maximum(peak, z[1])
        if best is None or best["score"] < row["score"]:
            best = row
        if e == e0 and ph == ph0:
            j = np.argmin(abs(freq - 1.0 / p0))
            assert abs(curve[j]["day"] - p0) < 1.0e-6
            shape_score = curve[j]["score"]
        if ph == 0.0:
            print(label, e, round(peak[0], 3), flush=True)
    assert np.isfinite(shape_score) and abs(peak[0] - best["score"]) < 1.0e-5
    tag = best["day"]
    beta = coefficients(best, "score")
    w = m.fixed(tag, best["ecc"], best["phase"], beta)
    fit = m.fit(r["theta"], offset=w)
    assert fit["ok"]
    out = []
    for j, method in enumerate(("Gaussian", "7 d bins", "7 d gaps")):
        z = peak[1 + j * N : 1 + (j + 1) * N]
        a = (z >= peak[0]).sum()
        out.append(
            dict(
                data=label,
                n_a=(~m.b).sum(),
                n_b=m.b.sum(),
                noise=method,
                seed=seed,
                groups=group[j],
                chi0=r["chi"],
                gain_fixed=r["chi"] - fixed["chi"],
                gain_same_shape=shape_score,
                period=tag,
                ecc=best["ecc"],
                phase=best["phase"],
                axis=best["fit_cap_mas"],
                dark_mj=calc_mass(tag, best["fit_cap_mas"], HOST, PLX),
                gain=peak[0],
                refit_gain=r["chi"] - fit["chi"],
                n=N,
                above=a,
                global_p=(1 + a) / (N + 1),
                threshold_95=np.quantile(z, 0.95),
            )
        )
    print(label, round(tag, 3), round(peak[0], 2), [x["global_p"] for x in out], flush=True)
    null = [
        dict(
            data=label,
            draw=j + 1,
            Gaussian=peak[1 + j],
            bins=peak[1 + N + j],
            gaps=peak[1 + 2 * N + j],
        )
        for j in range(N)
    ]
    return out, null


def main():
    meta, _ = ccd()
    out = []
    null = []
    for j, label in enumerate(
        ("matched", "scatter", "all unblended", "without extreme", "drift", "joint")
    ):
        a, b = repeat(label, meta, j)
        out.extend(a)
        null.extend(b)
        save("results/scr_repeat.csv", out)
        save("results/scr_repeat_null.csv", null)


if __name__ == "__main__":
    main()
