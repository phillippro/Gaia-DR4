"""Train a fixed, volume-preserving proposal for the dual holdout's curved orbit family."""
import numpy as np
from sklearn.mixture import GaussianMixture
from secular import OUT
from refine import transform, features, Proposal


def train_curved(path):
    if any(path.glob("production*.npz")):
        raise FileExistsError(path)
    training = []
    for i in range(4):
        with np.load(OUT / "anchor" / f"production{i}.npz") as z:
            training.append(z["p"].reshape(-1, 24))
    x = np.vstack(training)
    t = transform(x)
    # The operation leaves both velocity coordinates and noise scales untouched.
    # Include both linear velocity terms in the regression but retain them in t.
    F = features(t)
    A = np.c_[np.ones(len(t)), t[:, 10:12], F]
    shear = np.linalg.lstsq(A, t, rcond=None)[0][3:]
    shear[:, 10:12] = 0.0
    shear[:, 15:] = 0.0
    offset = F @ shear
    t -= offset
    np.testing.assert_allclose(t[:, 10:12], x[:, 10:12], rtol=0, atol=0)
    np.testing.assert_allclose(t + features(t) @ shear, transform(x), atol=2.0e-11)
    models = dict(shear=shear, rw=np.linalg.cholesky(np.cov((x - offset).T)))
    for i, sl in enumerate([slice(0, 15), slice(15, 24)]):
        a = t[:, sl]
        mean = a.mean(0)
        L = np.linalg.cholesky(np.cov(a.T))
        u = np.linalg.solve(L, (a - mean).T).T
        g = GaussianMixture(
            n_components=[16, 3][i],
            tol=0.002,
            reg_covar=0.0001,
            max_iter=200,
            random_state=8031 + i,
        ).fit(u)
        if not g.converged_:
            raise RuntimeError("Pilot proposal optimization did not converge")
        models[f"m{i}"] = mean + g.means_ @ L.T
        models[f"L{i}"] = L @ np.linalg.cholesky(g.covariances_) * 0.97
        models[f"w{i}"] = g.weights_
        print("sheared proposal", i, g.n_iter_, flush=True)
    np.savez(path / "proposal.npz", **models)
    proposal = Proposal(path / "proposal.npz")
    assert np.isfinite(proposal.logq(x[:1000])).all()
