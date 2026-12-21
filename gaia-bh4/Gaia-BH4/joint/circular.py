from fit import *
import scipy.stats as stats
from scipy.special import expit


def circ(q):
    x = q.copy()
    x[:, 2:4] = 0
    return np.where((abs(q[:, 2:4]) < 0.35).all(1), lp(x, 1, 1), -np.inf)


for seed in [101, 252]:
    np.random.seed(seed)
    q = np.load("4_" + str(seed) + ".npy")[-1]
    sam = emcee.EnsembleSampler(
        len(q), 12, circ, vectorize=True, moves=emcee.moves.DEMove()
    )
    sam.run_mcmc(q, 1300)
    t = sam.get_chain(discard=480)
    x = t[:320].reshape(-1, 12)
    a = t[320::3].reshape(-1, 12)
    mu = x.mean(0)
    ss = x.std(0)
    prop = stats.multivariate_t(np.zeros(12), np.cov(((x - mu) / ss).T), df=9)
    b = prop.rvs(len(a))

    def diff(y):
        return (
            np.concatenate([circ(q) for q in np.array_split(y * ss + mu, 60)])
            - prop.logpdf(y)
            + log(ss).sum()
        )

    u = diff(b)
    v = diff((a - mu) / ss)
    z = np.median(v)
    for _ in range(20):
        z += log(expit(u - z).mean() / expit(z - v).mean())
    a[:, 2:4] = 0
    dl = np.concatenate([lp(q, 0, 0) - lp(q, 1, 1) for q in np.array_split(a, 60)])
    print("circular lnBF GR/N", log(len(dl)) - logsumexp(dl))
    print("BH4 circular GR lnZ", seed, z, flush=True)
