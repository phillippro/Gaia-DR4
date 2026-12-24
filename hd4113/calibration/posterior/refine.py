"""Independent Metropolis chains with a frozen proposal trained only on pilot ensembles."""
import argparse
import time
import numpy as np
from scipy.special import gammaln, logsumexp
from model import DIR, data, Model
from diagnostics import load

# Transform nonnegative scales to reduce skew. The target remains in physical coordinates.
SOFT = np.array([1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 40.0])
DF = 18.0


def transform(x, soft=SOFT):
    y = x.copy()
    # Only a final block of signed offset coordinates is left untransformed.
    k = int(np.isfinite(soft).sum())
    if not (np.isfinite(soft[:k]).all() and np.isinf(soft[k:]).all()):
        raise ValueError("Signed coordinates must be last")
    y[:, 15:15+k] = np.log(x[:, 15:15+k] + soft[:k])
    return y


def features(x):
    # A triangular shear to account for energy changing with transverse
    # velocity in the less constrained comparison. Its Jacobian is one.
    t = x[:, 11]
    r = x[:, 10] - 1.3
    return np.c_[t * t, t ** 3, t ** 4, r * r, t * r, t * t * r, r ** 3]


def train(folder):
    if any(folder.glob("production*.npz")):
        raise FileExistsError(f"Existing production runs in {folder}, refusing to replace proposal")
    from sklearn.mixture import GaussianMixture

    second = folder.name == "nohip2"
    if second:
        from report import chains

        p, _, _ = chains("nohip")
    else:
        p, _, _ = load(folder, 2, 6)
    rng = np.random.default_rng(7314)
    x = p.reshape(-1, 24)
    x = x[rng.choice(len(x), size=24000, replace=False)]
    t = transform(x)
    models = {}
    if second:
        F = features(t)
        design = np.c_[np.ones(len(t)), t[:, 10:12], F]
        shear = np.linalg.lstsq(design, t, rcond=None)[0][3:]
        shear[:, 10:12] = 0
        shear[:, 15:] = 0
        models["shear"] = shear
        t -= F @ shear
    for j, sl in enumerate([slice(0, 15), slice(15, 24)]):
        a = t[:, sl]
        loc = a.mean(axis=0)
        L = np.linalg.cholesky(np.cov(a.T))
        y = np.linalg.solve(L, (a - loc).T).T
        m = GaussianMixture(
            n_components=[12, 3][j], max_iter=150, tol=2e-3, random_state=7314 + j, reg_covar=1e-4
        ).fit(y)
        C = L @ np.linalg.cholesky(m.covariances_) * 0.97
        models[f"m{j}"] = loc + m.means_ @ L.T
        models[f"L{j}"] = C
        models[f"w{j}"] = m.weights_
        print("frozen proposal", j, m.n_iter_, m.converged_, flush=True)
    models["rw"] = np.linalg.cholesky(np.cov(x.T))
    np.savez(folder / "proposal.npz", **models)


class Proposal:
    def __init__(self, filename):
        with np.load(filename) as a:
            self.soft = a["soft"] if "soft" in a else SOFT
            self.shear = a["shear"] if "shear" in a else None
            self.rw = a["rw"]
            self.groups = [(a[f"m{j}"], a[f"L{j}"], a[f"w{j}"]) for j in range(2)]
        self.nsoft = int(np.isfinite(self.soft).sum())
        self.parts = []
        for center, L, w in self.groups:
            k = center.shape[1]
            norm = (
                np.log(w)
                - np.linalg.slogdet(L)[1]
                + gammaln((DF + k) / 2)
                - gammaln(DF / 2)
                - k / 2 * np.log(np.pi * DF)
            )
            self.parts.append((center, np.linalg.inv(L), norm))

    def draw(self, rng, n):
        blocks = []
        for center, L, w in self.groups:
            i = rng.choice(len(w), size=n, p=w)
            z = rng.normal(size=(n, center.shape[1])) * np.sqrt(DF / rng.chisquare(DF, size=(n, 1)))
            blocks.append(center[i] + np.einsum("nij,nj->ni", L[i], z))
        y = np.hstack(blocks)
        k=self.nsoft
        y[:, 15:15+k] = np.exp(y[:, 15:15+k]) - self.soft[:k]
        if self.shear is not None:
            y += features(y) @ self.shear
        return y

    def logq(self, x):
        z = transform(x, self.soft)
        if self.shear is not None:
            z -= features(z) @ self.shear
        result = -z[:, 15:15+self.nsoft].sum(axis=1)
        for sl, (center, inv, norm) in zip([slice(0, 15), slice(15, None)], self.parts):
            d = z[:, None, sl] - center
            u = np.einsum("cij,ncj->nci", inv, d)
            l2 = np.sum(u * u, axis=2)
            result += logsumexp(norm - 0.5 * (DF + d.shape[-1]) * np.log1p(l2 / DF), axis=1)
        return result


def sample(folder, model, index, steps=16000, n=6, seed_offset=0, proposal=None):
    """Independent chains. Fixed mix of global t proposals and symmetric local random walks."""
    if proposal is None:
        proposal = Proposal(folder / "proposal.npz")
    rng = np.random.default_rng(
        710004 + seed_offset + index + (100 if folder.name == "nohip2" else 0)
    )
    filename = folder / f"production{index}.npz"

    def logp(x):
        v = model(x)
        v[(np.abs(x[:, [3, 6, 8]]) > np.pi).any(axis=1)] = -np.inf
        return v

    if filename.is_file():
        raise FileExistsError(filename)
    x = proposal.draw(rng, n)
    for _ in range(500):
        bad = ~np.isfinite(logp(x))
        if not bad.any():
            break
        x[bad] = proposal.draw(rng, bad.sum())
    lp = logp(x)
    assert np.all(np.isfinite(lp))
    q = proposal.logq(x)
    trace = np.empty((steps, n, x.shape[1]))
    density = np.empty((steps, n))
    hits = np.zeros(3)
    counts = np.zeros(3)
    tic = time.monotonic()
    for first in range(0, steps, 100):
        block = min(steps - first, 100)
        draws = proposal.draw(rng, n * block)
        kinds = rng.choice(3, size=block, p=[0.6, 0.3, 0.1])
        scores = proposal.logq(draws).reshape(block, n)
        probs = logp(draws).reshape(block, n)
        draws = draws.reshape(block, n, x.shape[1])
        for i, kind in enumerate(kinds):
            if kind == 0:
                y, v, z = draws[i], probs[i], scores[i]
                ratio = v - lp + q - z
            else:
                delta = (rng.normal(size=x.shape) @ proposal.rw.T) * rng.uniform(0.16, 0.52, (n, 1))
                if kind == 2:
                    delta[:, :15] = 0.0
                    delta[:, 15:] *= 1.85
                y = x + delta
                if proposal.shear is not None and kind == 1:
                    # A symmetric random walk in the sheared coordinates.
                    y += (features(y) - features(x)) @ proposal.shear
                v = logp(y)
                ratio = v - lp
                z = q.copy()
            take = np.log(rng.random(n)) < ratio
            if kind != 0 and take.any():
                z[take] = proposal.logq(y[take])
            x[take] = y[take]
            lp[take] = v[take]
            q[take] = z[take]
            hits[kind] += take.sum()
            counts[kind] += n
            trace[first + i] = x
            density[first + i] = lp
        if (first + block) % 2000 == 0:
            print(
                index,
                first + block,
                "seconds",
                round(time.monotonic() - tic, 1),
                "accept",
                hits / counts,
                "medians",
                np.median(x[:, [5, 13, -2, -1]], axis=0),
                flush=True,
            )
    np.savez(filename, p=trace, lp=density, hits=hits, counts=counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["shared", "nohip", "nohip2"])
    parser.add_argument("action", help="train or independent seed index 0..3")
    parser.add_argument("--steps", type=int, default=16000)
    args = parser.parse_args()
    folder = DIR / args.case
    folder.mkdir(exist_ok=True, parents=True)
    if args.action == "train":
        train(folder)
    else:
        sample(folder, Model(data(), hip=args.case == "shared"), int(args.action), args.steps)
