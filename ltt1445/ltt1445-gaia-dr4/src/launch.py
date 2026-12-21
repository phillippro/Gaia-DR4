from fit import *
from scipy.optimize import least_squares

np.random.seed(int(sys.argv[2]))


def reg(q):
    return np.r_[
        residual(q),
        (q[12] + q[2] / sum(q[1:3]) * q[14] - float(sys.argv[3]) * 0.7) / 0.06,
    ]


q = np.load("mainmap.npy")
q[12] = 0.25 + 0.71 * float(sys.argv[3])
if extra:
    q = np.r_[q, 0.0, 0.0]
sol = least_squares(reg, q, x_scale="jac", ftol=1e-9)
q = sol.x
print("fit", q, reg(q) @ reg(q), elements(q), flush=True)
L = np.linalg.cholesky(np.linalg.inv(sol.jac.T @ sol.jac))


def prob(x):
    a = q + L @ x
    if abs(a[12] + a[2] / sum(a[1:3]) * a[14]) < 0.3:
        return -np.inf
    res = lp(a)
    if np.isfinite(res):
        A, e, _, _, b, *_ = elements(a)
        if A * (1 - e) < 2.5 * b:
            return -np.inf
    return res


walkers = 40
w = []
while len(w) < walkers:
    x = np.random.randn(len(q)) * 0.25
    if np.isfinite(prob(x)):
        w.append(x)
sam = emcee.EnsembleSampler(walkers, len(q), prob)
for j in range(4):
    state = sam.run_mcmc(np.array(w) if not j else None, 600)
    chain = sam.get_chain()
    np.save(mode, chain[::6] @ L.T + q)
    print(
        "accept",
        sam.acceptance_fraction.mean(),
        sam.get_autocorr_time(tol=0),
        flush=True,
    )
