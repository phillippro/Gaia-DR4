from sim import *
from scipy.linalg import solve_triangular

rng = np.random.default_rng(722)
rows = []
for n, y, c, s, f in [
    (22, 11, 10, 3, 0),
    (22, 12, 20, 5, 0),
    (22, 16, 10, 5, 0),
    (4, 6, 10, 50, 0),
    (4, 9, 10, 100, 0),
    (4, 11, 10, 50, 0.01),
]:
    q, p = load(n)
    ref = refq(q)
    x = q[rng.choice(len(p), size=1000, p=p)]
    for j in range(40):
        t = plan(n, y, c, ref, rng, True)
        D, g = orbit(n, x[j * 25 : (j + 1) * 25], np.tile(t, (25, 1)), f)
        E = rng.normal(size=g.shape)
        for amp in [0, 0.5, 1]:
            L = np.linalg.cholesky(
                np.eye(len(t)) + amp**2 * np.exp(-np.abs(t[:, None] - t) / 20)
            )
            W = solve_triangular(L, np.eye(len(t)), lower=True) / s
            r = proj(W @ D, g @ W.T, y, c, False)
            norm = np.linalg.norm(r, axis=1)
            rows.append(
                [
                    n,
                    y,
                    c,
                    s,
                    f,
                    amp,
                    np.mean(ndtr(norm - 5)),
                    np.mean(norm + (r * E).sum(1) / norm >= 5),
                ]
            )
d = pd.DataFrame(
    rows, columns="n seasons cadence sigma fix red_fraction expected recovered".split()
)
d = d.groupby(list(d.columns[:6])).mean()
print(d)
d.to_csv("stress.csv")
