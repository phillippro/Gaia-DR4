"""Search AL 189 B again for faster motion, conditional on the slow binary."""
import numpy as np

from aljoint import MASS, PLX, Fit
from inventory import read, save
from orbits import alpha, calc_mass


def adjust(f, slow):
    p, e, h = [float(slow[k]) for k in ["period_d", "ecc", "phase"]]
    C = np.array([float(slow[x]) for x in "AFBG"])
    design = f.basis(p, e, h)
    cols = [f.X, design]
    # Fit local shifts in the binary period, eccentricity and phase alongside
    # a new circular orbit. At e=0 the phase is in the four sky coefficients.
    for j in range(3 if e else 1):
        a = np.array([p, e, h])
        b = a.copy()
        a[j] += 1.0e-5
        b[j] -= 1.0e-5
        cols.append(((f.basis(*a) - f.basis(*b)) @ C)[:, None] * 0.5e5)
    q = np.linalg.qr(f.L @ np.column_stack(cols))[0]
    H = f.L - q @ (q.T @ f.L)
    return H, H @ f.y, q


def test(f, slow, seed, model, ntrial=2047, over=6):
    L, y, Q = adjust(f, slow)
    span = np.ptp(f.t)
    idx = np.flatnonzero(f.part != "A")
    L = L[:, idx]
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(len(y), ntrial))
    a = y[:, None] * rng.choice([-1.0, 1.0], (f.g.max() + 1, ntrial))[f.g]
    draws = np.column_stack([y, a, z])
    rss = np.sum((draws - Q @ (Q.T @ draws)) ** 2, axis=0)
    Y = np.ascontiguousarray(draws / np.sqrt(rss), dtype="f4")
    grid = np.linspace(1.0 / 300.0, 1.0, int(np.ceil(over * span * (1.0 - 1.0 / 300.0))) + 1)
    scores = np.empty(len(grid))
    laws = [(1.0, 300.0), (1.0, 60.0), (10.0, 300.0), (60.0, 120.0)]
    best = np.zeros((len(laws), Y.shape[1]))
    for j in range(0, len(grid), 256):
        freq = grid[j : j + 256]
        phase = freq[:, None] * f.t[idx] * 2.0 * np.pi
        c, s = np.cos(phase), np.sin(phase)
        u, v = f.east[idx], f.north[idx]
        M = L @ np.stack([c * u, s * u, c * v, s * v], axis=2)
        Z = np.linalg.qr(M)[0].transpose(0, 2, 1).reshape(-1, len(y)).astype("f4")
        det = Z @ Y
        gain = np.sum(det.reshape(len(freq), 4, -1) ** 2, axis=1)
        scores[j : j + len(freq)] = gain[:, 0]
        for i, (a, b) in enumerate(laws):
            sub = (freq >= 1.0 / b) & (freq <= 1.0 / a)
            if np.any(sub):
                best[i] = np.maximum(best[i], gain[sub].max(axis=0))
    out = []
    for i, (low, high) in enumerate(laws):
        ok = (grid >= 1.0 / high) & (grid <= 1.0 / low)
        k = np.where(ok)[0][np.argmax(scores[ok])]
        p = 1.0 / grid[k]
        power = best[i]
        B = L @ f.basis(p)[idx]
        c = np.linalg.lstsq(B, y, rcond=None)[0]
        amp = np.linalg.norm(c.reshape(2, 2), 2)
        d = dict(
            model=model,
            slow_p=slow["period_d"],
            slow_e=slow["ecc"],
            low=low,
            high=high,
            seed=seed,
            frequencies=ok.sum(),
            n=len(y),
            df=len(y) - Q.shape[1],
            chi0=y @ y,
            peak=p,
            gain=power[0] * rss[0],
            fraction=power[0],
            axis_mas=amp,
            apparent_dark_mj=(
                calc_mass(p, amp, MASS, PLX) if amp <= alpha(p, 1.0e4, MASS, PLX) else None
            ),
            cap_13_mas=alpha(p, 13.0, MASS, PLX),
            draws=ntrial,
        )
        for kind, v in [("wild", power[1 : ntrial + 1]), ("gaussian", power[1 + ntrial :])]:
            k = int(np.sum(v >= power[0]))
            d[kind + "_count"] = k
            d[kind + "_fap"] = (1 + k) / (1 + ntrial)
        out.append(d)
        print(
            model,
            low,
            high,
            round(p, 4),
            round(amp, 3),
            round(d["apparent_dark_mj"] or np.inf, 2),
            d["wild_fap"],
            d["gaussian_fap"],
            flush=True,
        )
    return out


def main():
    out = []
    for i, (name, scenario, shape, params) in enumerate(
        [
            ("Gaia only", "Gaia only", "circular", dict(sample="B")),
            ("joint", "standard", "circular", dict(sample="B+ir")),
            ("eccentric", "standard", "eccentric", dict(sample="B+ir")),
            ("rescaled", "rescaled", "circular", dict(sample="B+ir", gaia_err="null", rho=0.5)),
        ]
    ):
        r = next(
            z
            for z in read("results/al_kepler.csv")
            if z["scenario"] == scenario and z["limit"] == "free" and z["shape"] == shape
        )
        f = Fit(plx="fixed", **params)
        out += test(f, r, 44102 + i, name)
        save("results/al_short.csv", out)


if __name__ == "__main__":
    main()
