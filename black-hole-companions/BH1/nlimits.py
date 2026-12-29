from search import *
from limits import limits
from inject import masses

f, D, W, res, sig = fit()
U, te = basis(f, D, W)
R = f.fun
q = np.load("ntraj.npz")
meta = q["metadata"]
rng = np.random.default_rng(2329)
cut = np.max(np.quantile(np.load("search_full.npz")["null"], 0.99, axis=1))
for typ in ["A", "B"]:
    rows = []
    rng = np.random.default_rng(2329)
    for k in range(0, len(meta), 128):
        ix = slice(k, k + 128)
        P, trial, I, e, period, ok = meta[ix].T
        n = len(P)
        S = q[typ][ix] * W
        noise = rng.choice([-1.0, 1.0], (n, len(W))) * R
        g = trial % 2 == 0
        noise[g] = rng.normal(size=noise[g].shape)
        a = (U @ S.T.astype("f")).reshape(-1, 2, n)
        b = (U @ noise.T.astype("f")).reshape(-1, 2, n)
        aa = (a * a).sum(1)
        ab = 2 * (a * b).sum(1)
        bb = (b * b).sum(1)
        for m in masses:
            amp = m / 30
            power = aa * amp**2 + ab * amp + bb
            peak = 1 / freq[power.argmax(0)]
            score = power.max(0)
            rec = (score > cut) & (abs(peak / period - 1) < 0.01)
            rows.append(np.c_[P, trial, I, e, period, np.full(n, m), peak, score, rec])
    pd.DataFrame(
        np.vstack(rows),
        columns="bin trial I e period mass peak score recovered".split(),
    ).to_csv(typ + ".csv.gz", index=False)
    limits([typ + ".csv.gz"], "limits" + typ)
