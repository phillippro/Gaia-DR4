"""Physical circular inner-orbit check conditional on the strongest peak and the fitted distance."""

from scan import *


def follow(i):
    z = np.load("chain/" + i + ".npz")
    a = np.load("data/" + i + ".npz")
    q = np.load("tests/" + i + ".npz")
    A, D, y = a["A"], a["D"], a["y"]
    p = z["p"]
    ir = A[:, 3] > 0
    pl = z["pl"]
    scale = max(1, np.sqrt(z["chi"]))
    np.random.seed(int(i) % 2147483647)
    inv = np.linalg.pinv(D)
    P = q["pbest"][0]
    m1 = df.loc[i].m1

    def err(v, full=False):
        l, mu, ci, node, phase = v[-5:]
        mass = np.exp(mu) / 1047.35
        period = np.exp(l)
        a1 = (period / 365.25) ** (2 / 3) * mass / (mass + m1) ** (2 / 3)
        K = 2 * pi * 4.74047 * a1 * 365.25 / period * np.sqrt(1 - ci**2)
        if full:
            return K, a1 * pl
        r = (
            y
            - orbit(v[:-5], A)
            - orbit([l, 0, phase, a1 * pl, np.arccos(ci), node, 0, K], A)
        )
        return (r - D @ (inv @ r)) / scale

    rng = np.random.default_rng(199)
    span = np.ptp(A[:, 0])
    w = P / span * 0.75
    lo = np.r_[
        p[0] - 0.04,
        0.0000001,
        -45,
        1e-8,
        1e-7,
        -45,
        -45,
        ([0] if len(p) == 8 else []),
        np.log(P) - w,
        np.log(0.05),
        -0.99999,
        -40,
        -40,
    ]
    hi = np.r_[
        p[0] + 0.04,
        0.981,
        45,
        2100,
        pi - 1e-7,
        45,
        45,
        ([700] if len(p) == 8 else []),
        np.log(P) + w,
        np.log(310),
        0.99999,
        40,
        40,
    ]
    fits = []
    for j in range(9):
        start = np.r_[
            p, np.log(P), np.log(40), rng.uniform(-0.9, 0.9), rng.uniform(-pi, pi, 2)
        ]
        fits.append(
            least_squares(err, start, bounds=(lo, hi), x_scale="jac", max_nfev=120)
        )
    f = min(fits, key=lambda q: q.cost)
    p2 = f.x

    def prob(v):
        if not (np.all(v > lo) and np.all(v < hi)):
            return -np.inf
        r = err(v)
        return -0.5 * (r @ r) + np.log(np.sin(v[4]))

    sig = np.clip(np.linalg.norm(np.linalg.pinv(f.jac), axis=1) * 0.07, 1e-8, 0.03)
    init = (
        np.clip(p2 + np.random.randn(32, len(p2)) * sig, lo + 1e-8, hi - 1e-8)
        + np.random.rand(32, len(p2)) * 1e-10
    )
    sam = emcee.EnsembleSampler(32, len(p2), prob)
    sam.run_mcmc(init, 600, skip_initial_state_check=True)
    c = sam.get_chain(discard=300, thin=3, flat=True)
    np.savez_compressed("second/" + i, p=p2, chain=c)
    delta = (z["R"] / scale) ** 2 - f.fun**2
    return [
        i,
        df.loc[i].origin,
        P,
        *np.percentile(np.exp(c[:, -5]), [16, 50, 84]),
        *np.percentile(np.exp(c[:, -4]), [16, 50, 84]),
        *err(p2, True),
        sum(delta),
        sum(delta[ir]),
        sum(delta[~ir]),
        sum(delta) - 5 * np.log(len(y)),
        sam.acceptance_fraction.mean(),
    ]


if __name__ == "__main__":
    Path("second").mkdir(exist_ok=True)
    x = pd.read_csv("results.csv", dtype={"id": str})
    sel = x[(x.pgauss < 0.01) | (x.name == "OO1+001") | (x.power > x.threshold)]
    with Pool(5) as pool:
        rows = pool.map(follow, sel.id)
    tab = pd.DataFrame(
        rows,
        columns="id name seed P16 P50 P84 mass16 mass50 mass84 Kfit alphafit gain gainRV gainAL BICgain accept".split(),
    )
    tab.to_csv("follow.csv", index=False)
    print(tab.round(3).to_string(index=False))
