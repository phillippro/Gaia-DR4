from fit import *
import time

seed = int(sys.argv[2])
np.random.seed(seed)
q, C = best()
nw = 36
N = 1650
w = np.tile(q, (nw, 1))
w[:, :9] += np.random.randn(nw, 9) @ np.linalg.cholesky(C).T * 0.6
w[:, 9:] += np.random.randn(nw, 3) * 0.45
sam = emcee.EnsembleSampler(
    nw,
    12,
    lp,
    vectorize=True,
    moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.StretchMove(), 0.2)],
)
t0 = time.time()
for i, _ in enumerate(sam.sample(w, iterations=N)):
    if i % 400 == 399:
        print(i, time.time() - t0, sam.acceptance_fraction.mean(), flush=True)
s = sam.get_chain(discard=550)
np.save("_".join(sys.argv[1:]) + ".npy", s)
print(sam.get_autocorr_time(tol=0), flush=True)
