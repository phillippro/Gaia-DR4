from fit import *
from scipy.stats import multivariate_t
from scipy.special import expit
import json


def bat(Q, mode=(0, 0)):
    return np.concatenate([lp(q, *mode) for q in np.array_split(Q, len(Q) // 120 + 1)])


def bridge(q, train):
    mu = train.mean(0)
    s = train.std(0)
    a = (train - mu) / s
    g = multivariate_t(np.zeros(12), np.cov(a.T), df=8)
    b = g.rvs(size=len(q))
    bq = b * s + mu
    v = bat(bq) - g.logpdf(b) + log(s).sum()
    w = bat(q) - g.logpdf((q - mu) / s) + log(s).sum()
    val = np.median(w)
    for _ in range(25):
        val += log(expit(v - val).mean() / expit(val - w).mean())
    return val, expit(val - w).mean()


def calc(seed):
    name = "_".join([str(num), str(seed)] + sys.argv[2:])
    np.random.seed(seed)
    s = np.load(name + ".npy")
    train = s[:450].reshape(-1, 12)
    q = s[460::4].reshape(-1, 12)
    Z, ov = bridge(q, train)
    base = bat(q)
    out = dict(name=name, lnZ0=Z, bridge_overlap=ov)
    for k, mode in [
        ("GR", (1, 1)),
        ("dyn", (1, 0)),
        ("E", (0, 1)),
        ("minus", (-1, -1)),
        ("two", (2, 2)),
    ]:
        dl = bat(q, mode) - base
        w = np.exp(dl - logsumexp(dl))
        out[k] = logsumexp(dl) - log(len(dl))
        if k == "GR":
            out["weight_fraction"] = 1 / (w @ w * len(w))
            blocks = np.exp(dl).reshape(10, -1).mean(1)
            out["err"] = np.std(log(blocks), ddof=1) / sqrt(10)
            md = np.vstack([orbit(u, 1, 1)[1] for u in np.array_split(q, 100)])
            h = np.c_[
                q[:, 0],
                (np.hypot(q[:, 2], q[:, 3]) if num == 4 else q[:, 2]),
                np.rad2deg(np.arccos(q[:, 5])),
                q[:, 7],
                md[:, 0],
                md[:, 1],
                md[:, 3],
                2 * md[:, 4] * 1000,
                np.exp(q[:, 9:]),
            ]
            np.savetxt(
                name + ".csv",
                np.c_[h, w],
                delimiter=",",
                header="P_d,e_t,i_deg,parallax_mas,MBH_solar,K_kms,advance_asyr,Einstein_pp_ms,jAL_mas,jRVS_kms,jGround_kms,weight",
            )
            np.savez_compressed(name + ".npz", q=q, ln_ratio=dl)
    print(out, flush=True)
    json.dump(out, open(name + ".json", "w"))


for seed in ([777] if len(sys.argv) > 2 else [101, 252]):
    calc(seed)
