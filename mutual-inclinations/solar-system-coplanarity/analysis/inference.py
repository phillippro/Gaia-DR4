"""Deterministic quadrature, marginal likelihoods and leave-one-host-out scores."""
import numpy as np
from scipy.special import logsumexp

from inputs import pairs


def posterior(log_prior, log_likelihood):
    """Prior masses on quadrature cells. KL in nats, ESS counts weighted cells."""
    log_prior = log_prior - logsumexp(log_prior)
    log_joint = log_prior + log_likelihood
    log_z = logsumexp(log_joint)
    p = np.exp(log_joint - log_z)
    return (
        p,
        dict(
            logZ=log_z, kl_nats=np.sum(p * log_likelihood) - log_z, grid_ess=1 / np.sum(p ** 2)
        ),
    )


def fit(log_prior, terms):
    """terms() yields one vector of integrated log likelihoods per independent host.

    Two passes keep memory independent of the number of hosts. The full model
    and every omitted-host model integrate over the same normalized prior.
    """
    total = sum(terms())
    p, info = posterior(log_prior, total)
    joint = log_prior - logsumexp(log_prior) + total
    loo = np.array([info["logZ"] - logsumexp(joint - x) for x in terms()])
    return p, info, loo


def contrast(loo, reference):
    d = loo - reference
    return d.sum(), np.sqrt(len(d) * np.var(d, ddof=1))


def quantiles(values, p, order=None):
    if order is None:
        order = np.argsort(values)
    w = p[order]
    return np.interp([0.025, 0.5, 0.975], w.cumsum() - 0.5 * w, values[order])


def prior_mass(s, ds, prior):
    if prior == "log":
        return np.full(len(s), 1 / len(s))
    if prior == "flat":
        return ds / ds.sum()
    raise ValueError(prior)


class Model:
    """A single family, unrestricted mixture or explicit cold + warm alternative."""

    def __init__(self, name, edges, cuts, order=26):
        self.name = name
        self.family = "Rayleigh" if name in ("Mixture", "Cold") else name
        self.cuts = cuts
        self.edges = [edges]
        if name == "Cold":
            # Separate, normalized priors. Never truncate a posterior after fitting.
            n = (len(edges) - 1) // 2
            self.edges = [np.geomspace(0.1, 2, n + 1), np.geomspace(5, 60, n + 1)]
        self.width = np.concatenate([np.sqrt(e[1:] * e[:-1]) for e in self.edges])
        self.f = None
        if name in ("Mixture", "Cold"):
            if name == "Mixture":
                i, j = np.triu_indices(len(self.width))
            else:
                i, j = np.indices((n, n)).reshape(2, -1)
                j = j + n
            nodes, weights = np.polynomial.legendre.leggauss(order)
            self.i, self.j = i, j
            self.f = (1 + nodes[:, None]) / 2
            self.weights = weights[:, None] / 2
        self.values = {}
        for cut in cuts:
            cdf = self.combine(pairs.cdf(self.family, cut, self.width))
            self.values[cut] = cdf, np.argsort(cdf)

    def combine(self, x):
        if self.f is None:
            return x
        return (self.f * x[self.i] + (1 - self.f) * x[self.j]).ravel()

    def log_prior(self, prior):
        mass = np.concatenate([prior_mass(e[:-1], np.diff(e), prior) for e in self.edges])
        if self.f is None:
            return np.log(mass)
        joint = mass[self.i] * mass[self.j]
        if self.name == "Mixture":
            # Collapse the two symmetric label permutations, except on the diagonal.
            joint *= np.where(self.i == self.j, 1, 2)
        return np.log((self.weights * joint).ravel())

    def basis(self, borders, likelihood, selection=None):
        cdf = pairs.cdf(self.family, borders[None, :], self.width[:, None])
        masses = np.diff(cdf, axis=1)
        if selection is not None:
            if (
                selection.shape != (len(borders) - 1,)
                or not np.isfinite(selection).all()
                or np.any(selection < 0)
                or np.any(selection > 1)
            ):
                raise ValueError("Expected one detection probability per angle bin")
            masses *= selection
            acceptance = masses.sum(axis=1)
            if np.any(acceptance <= 0):
                raise ValueError("Zero detection probability under a model")
            return np.maximum(likelihood @ masses.T, 1e-280), acceptance
        return np.maximum(likelihood @ masses.T, 1e-280)

    def evaluate(self, basis, prior, acceptance=None):
        # f describes the pre-selection population. Mix first, normalize second.
        log_norm = 0 if acceptance is None else np.log(self.combine(acceptance))

        def terms():
            for row in basis:
                yield np.log(self.combine(row)) - log_norm

        p, info, loo = fit(self.log_prior(prior), terms)
        intervals = []
        for cut, (y, ix) in self.values.items():
            lo, mid, hi = quantiles(y, p, ix)
            intervals.append(dict(cut_deg=cut, F025=lo, F50=mid, F975=hi, Fmean=p @ y))
        if self.name == "Cold":
            marginal = p.reshape(len(self.f), -1).sum(axis=1)
            q = quantiles(self.f.ravel(), marginal)
            info.update(zip(["cold025", "cold50", "cold975"], q))
        return intervals, info, loo
