from search import *
from dynamics import Pgrid
import multiprocessing as mp

masses = np.array(
    [1, 3, 5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 65, 80, 100, 125, 150, 200, 250, 300]
)


def run(index):
    P = Pgrid[index]
    rng = np.random.default_rng(7896 + index)
    # strata in mutual inclination. Each trial is paired across masses.
    I, e = np.meshgrid([0, 30, 60, 90, 120, 150, 180], [0.0, 0.25])
    I = np.repeat(I.ravel(), 64)
    e = np.repeat(e.ravel(), 64)
    n = len(I)
    periods = P * np.exp(rng.uniform(-0.018, 0.018, n))
    O = rng.uniform(0, 2 * pi, n)
    w = rng.uniform(0, 2 * pi, n)
    phase = rng.uniform(0, 2 * pi, n)
    # rotate a cone around the binary angular momentum vector
    h = np.array(
        [np.sin(p[4]) * np.sin(p[5]), -np.sin(p[4]) * np.cos(p[5]), np.cos(p[4])]
    )
    u = np.array([np.cos(p[5]), np.sin(p[5]), 0])
    v = np.cross(h, u)
    H = np.cos(np.deg2rad(I))[:, None] * h + np.sin(np.deg2rad(I))[:, None] * (
        np.cos(O)[:, None] * u + np.sin(O)[:, None] * v
    )
    ci = H[:, 2]
    node = np.arctan2(H[:, 0], -H[:, 1])
    trial = np.zeros((n, len(R)))
    for j in range(n):
        ax = (periods[j] / 365.25) ** (2 / 3) * (0.93) ** (-2 / 3) / 332946
        K = (
            2
            * pi
            * 1731.45684
            * ax
            * np.sqrt(1 - ci[j] ** 2)
            / periods[j]
            / np.sqrt(1 - e[j] ** 2)
        )
        trial[j, : len(y)] = orbit(
            te,
            periods[j],
            e[j],
            phase[j],
            np.arccos(ci[j]),
            node[j],
            w[j],
            K,
            ax * p[3],
        )[0]
    out = []
    for k in range(0, n, 112):
        ix = slice(k, k + 112)
        noise = rng.choice([-1.0, 1.0], size=(112, len(R))) * R
        noise[::2] = rng.normal(size=noise[::2].shape)
        A = (U @ (trial[ix] * W).T.astype("f")).reshape(-1, 2, 112)
        B = (U @ noise.T.astype("f")).reshape(-1, 2, 112)
        aa = np.sum(A * A, axis=1)
        ab = 2 * np.sum(A * B, axis=1)
        bb = np.sum(B * B, axis=1)
        for m in masses:
            amp = m * (0.93 / (0.93 + m / 332946)) ** (2 / 3)
            pow = aa * amp**2 + ab * amp + bb
            top = np.argmax(pow, axis=0)
            peak = 1 / freq[top]
            score = pow[top, np.arange(112)]
            detect = score > cut
            ok = detect & (abs(peak / periods[ix] - 1) < 0.01)
            out.append(
                np.column_stack(
                    [
                        np.full(112, P),
                        np.arange(k, k + 112),
                        periods[ix],
                        e[ix],
                        I[ix],
                        ci[ix],
                        phase[ix],
                        node[ix],
                        w[ix],
                        np.full(112, m),
                        peak,
                        score,
                        detect,
                        ok,
                    ]
                )
            )
    pd.DataFrame(
        np.vstack(out),
        columns="bin trial period e I ci M node omega mass peak score detected recovered".split(),
    ).to_csv("trials/" + str(P) + ".csv.gz", index=False, float_format="%.8g")
    print(P, flush=True)


if __name__ == "__main__":
    Path("trials").mkdir(exist_ok=True)
    f, D, W, res, sig = fit()
    U, te = basis(f, D, W)
    p = f.x
    R = f.fun
    cut = np.max(np.quantile(np.load("search_full.npz")["null"], 0.99, axis=1))
    with mp.get_context("fork").Pool(3) as pool:
        pool.map(run, range(len(Pgrid)))
