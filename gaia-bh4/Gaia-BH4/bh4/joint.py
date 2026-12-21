from gaia import *
import pandas as pd
from scipy.special import expit
from scipy.stats import multivariate_t

mode = sys.argv[1]
seed = int(sys.argv[2])
circ = "circ" in mode
pixel = "pix" in mode
lens = 2 if "shared" in mode else int("off" not in mode)
np.random.seed(seed)
phot = lib.phot
phot.argtypes = [ct.c_int] + [ptr] * 8 + [ct.c_int] * 2
phot.restype = None
dat = np.load(
    "phase" + ("pix" if pixel else ("rot" if "spot" in mode else "b")) + ".npz"
)
tt = dat["t"].copy()
data = dat["d"].copy()
floor = 0.4 if pixel else 1.0
tt[:, 2] = np.hypot(tt[:, 2] * 1.2, 0.26 * floor)
ph = np.arange(96) * 2 * pi / 96
sh = np.stack(
    [ph * 0 + 1 / sqrt(96)]
    + [np.cos(i * ph + j) / sqrt(48) for i in range(1, 5) for j in [0, -pi / 2]],
    axis=1,
)
sg = np.tile(
    np.array([100, 2.4, 2.4, 1.35, 1.35, 0.22, 0.22, 0.17, 0.17]) * sqrt(48) * floor,
    (8, 1),
)
if "loose" in mode:
    sg[:, 5:] *= 2
if "early" in mode:
    tt[4:, 2] = 1e5
if "late" in mode:
    tt[:4, 2] = 1e5
if "tight" in mode:
    sg[:, 5:] *= 0.35
if "omit" in mode:
    tt[:, 2] = 1e5
ini = np.array(
    [
        1.8777825,
        2.464,
        -0.002,
        -0.002,
        316,
        -0.15,
        5.94,
        1.256,
        1.12,
        -4,
        3.2,
        1.325,
        -2,
        1,
        0.64 * floor,
    ]
)
sig = np.array(
    [
        0.000013,
        0.017,
        0.009,
        0.009,
        8,
        0.11,
        0.10,
        0.009,
        0.04,
        0.5,
        0.17,
        0.09,
        0.28,
        0.16,
        0.08 * floor,
    ]
)
prior = np.array([1.12, -3, 2.5, 1.325, -2, 1, 0.72 * floor])
ps = np.array([0.04, 1, 1, 0.10, 0.30, 0.20, 0.20 * floor])
if "slow" in mode:
    prior[5] = 0.55
if "lowk" in mode:
    prior[4] = -2.4
if "highk" in mode:
    prior[4] = -1.7


def phys(q):
    P, _, h, k, K, ci, _, _, m, _, _, R, lk, F, d = q.T
    e2 = h * h + k * k
    mf = P * 86400 / (2 * pi * 1.3271244e11) * (K * sqrt((1 - e2) / (1 - ci**2))) ** 3
    b = mf + 2 * m
    for _ in range(6):
        b = np.cbrt(mf * (m + b) ** 2)
    a = np.cbrt((m + b) * 1.3271244e11 * (P * 86400 / 2 / pi) ** 2) / 695700
    C = 360 * 365.25 / P * 10**lk * (R / a) ** 5
    tide = C * 15 * b / m * (1 + 1.5 * e2 + 0.125 * e2 * e2) / (1 - e2) ** 5
    rot = C * F**2 * (1 + b / m) / (1 - e2) ** 2
    gr = (
        360
        * 365.25
        / P
        * 3
        * (m + b)
        * 1.3271244e11
        / (a * 695700 * 299792.458**2 * (1 - e2))
    )
    return b, a, tide, rot, gr


def evaluate(x, save=0):
    q = x.copy()
    if circ:
        q[:, 2:4] = 0
    b, a, tide, rot, gr = phys(q)
    v = np.ascontiguousarray(np.c_[q, tide + rot])
    lg, meta = like(v, 1, 1)
    z = np.empty((len(x), 8, 96)) if save else np.empty(1)
    l = np.empty(len(x))
    phot(len(x), v, z, meta, tt, sh, sg, data, l, lens, save)
    if save:
        return z, l, lg
    return lg + l


lo = np.array([1.877, 0, 200, -0.94, pi, 0.5])
hi = np.array([1.8785, 2 * pi, 450, 0.94, 3 * pi, 2])


def posterior(x):
    ok = (
        (x[:, 2] ** 2 + x[:, 3] ** 2 < 0.10**2)
        & (x[:, 14] > 0.1 * floor)
        & (x[:, 14] < 1.25 * floor)
        & (x[:, 8] > 0.3)
        & (x[:, 11] > 0.6)
        & (x[:, 13] > 0.05)
        & (x[:, 12] < -1.0)
    )
    X = x[:, [0, 1, 4, 5, 6, 7]]
    ok &= ((X > lo) & (X < hi)).all(1)
    y = np.full(len(x), -np.inf)
    if ok.any():
        q = x[ok]
        y[ok] = (
            evaluate(q)
            - 0.5 * np.sum(((q[:, 8:] - prior) / ps) ** 2, axis=1)
            - np.log(pi * 0.01)
        )
    return y


def bridge(x, y):
    mu = x.mean(0)
    sd = x.std(0)
    prop = multivariate_t(np.zeros(15), np.cov(((x - mu) / sd).T), df=7)

    def ratio(z):
        return (
            np.concatenate([posterior(u) for u in np.array_split(z * sd + mu, 60)])
            - prop.logpdf(z)
            + log(sd).sum()
        )

    v = ratio((y - mu) / sd)
    u = ratio(prop.rvs(len(y)))
    val = np.median(v)
    for _ in range(20):
        val += log(expit(u - val).mean() / expit(val - v).mean())
    return val, expit(val - v).mean()


if __name__ == "__main__":
    nw = 40
    z = ini + np.random.randn(nw, 15) * sig * 0.6
    sampler = emcee.EnsembleSampler(
        nw,
        15,
        posterior,
        vectorize=True,
        moves=[(emcee.moves.DEMove(), 0.75), (emcee.moves.StretchMove(), 0.25)],
    )
    name = mode + str(seed)
    for i, _ in enumerate(sampler.sample(z, iterations=1700)):
        if i % 500 == 499:
            print(i, sampler.acceptance_fraction.mean(), flush=True)
    c = sampler.get_chain(discard=650)
    x = c.reshape(-1, 15)
    np.save(name, x[::3])
    print("tau", sampler.get_autocorr_time(tol=0), flush=True)
    print("e", np.percentile(np.hypot(x[:, 2], x[:, 3]), [16, 50, 84, 95]), flush=True)
    print(
        "bridge", bridge(c[:430].reshape(-1, 15), c[430::4].reshape(-1, 15)), flush=True
    )
