"""Conservative operator norm bound for a projected orbit with four free coefficients.

Given a full rank design after noise whitening and nuisance projection, maximize
the largest singular value of a 2 x 2 coefficient matrix in its 99% ellipsoid.
The nominal confidence level is pointwise, with the covariance treated as known.
For each fixed sky and orbital direction pair the support function has a closed
form. Discretizing each circle costs at most sec(pi/(2*n)) in its supremum.
Apply this twice to guarantee an enclosure for the continuous optimum.
"""
import numpy as np
from scipy.stats import chi2


def orientations(n):
    # u and v span the two unoriented unit circles. Sign is absorbed by abs.
    phi = np.arange(n) * np.pi / n
    v = np.column_stack([np.cos(phi), np.sin(phi)])
    return np.einsum("ij,kl->ikjl", v, v).reshape(-1, 4)


def support(X, y, v, corr):
    """Return fit, extremal witness and conservative grid enclosure (same units as X)."""
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    cov = np.linalg.inv(X.T @ X)
    radius = np.sqrt(chi2.ppf(0.99, 4))
    centre = np.abs(v @ b)
    width = radius * np.sqrt(np.sum((v @ cov) * v, axis=1))
    j = np.argmax(centre + width)
    lower = centre[j] + width[j]
    high = lower * corr
    d = v[j]
    extremum = b + np.copysign(radius, d @ b) * (cov @ d) / np.sqrt(d @ cov @ d)
    size = np.linalg.norm(extremum.reshape(2, 2), 2)
    assert lower - 1.0e-8 <= size <= high + 1.0e-8
    return b, extremum, lower, high
