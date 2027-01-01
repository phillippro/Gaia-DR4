"""Conditional orbit and prediction checks for a fixed signed velocity curve.

Angles are radians, periods and times are Julian years relative to a common
epoch, velocities are km/s and angular scales and parallaxes are mas.
No catalogue, source identifier, file path or orbit reference is needed.
"""

from dataclasses import dataclass

import numpy as np
from numpy.polynomial import chebyshev
from scipy.optimize import brentq


AU_PER_YEAR = 4.74047046
TAU = 2 * np.pi


@dataclass(frozen=True)
class Curve:
    period: float
    eccentricity: float
    phase: float
    periastron: float
    amplitude: float

    @property
    def projected_axis(self):
        if self.period <= 0 or self.amplitude <= 0 or not 0 <= self.eccentricity < 1:
            raise ValueError("An elliptic orbit with a positive RV amplitude is required")
        return (self.period * self.amplitude * np.sqrt(1 - self.eccentricity**2)
                / (TAU * AU_PER_YEAR))

    def plane(self, time):
        """Return orbital-plane coordinates and signed RV before adding the zero point."""
        e = self.eccentricity
        mean = (self.phase + TAU * np.asarray(time) / self.period) % TAU
        left, right = np.zeros_like(mean), np.full_like(mean, TAU)
        for _ in range(55):
            u = (left + right) / 2
            low = (u - e * np.sin(u)) < mean
            left = np.where(low, u, left)
            right = np.where(low, right, u)
        u = (left + right) / 2
        a, b = np.cos(u) - e, np.sqrt(1 - e**2) * np.sin(u)
        c, s = np.cos(self.periastron), np.sin(self.periastron)
        x, y = a * c - b * s, a * s + b * c
        rv = self.amplitude * (x / (1 - e * np.cos(u)) + e * c)
        return x, y, rv


@dataclass(frozen=True)
class Orientation:
    inclination: float
    node: float
    axis: float
    parallax: float

    def as_vector(self):
        return np.array([self.axis * np.cos(self.node),
                         self.axis * np.sin(self.node), self.parallax])

    def pole(self):
        radius = np.sin(self.inclination)
        return np.array([radius * np.cos(self.node), radius * np.sin(self.node),
                         np.cos(self.inclination)])

    def distance(self, other):
        """Separation of directed orbit normals in degrees."""
        a, b = self.pole(), other.pole()
        return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b))


def response(curve, time, sine, cosine, parallax_factor, projection):
    """Build A + cos(i) B in the original measurement coordinate order.

    projection maps along-scan displacements to measured coefficients.
    Put the parallax and both accelerations first, then optional derivatives.
    """
    x, y, _ = curve.plane(time)
    sky = np.column_stack([cosine * x, sine * x, parallax_factor])
    tilt = np.column_stack([sine * y, -cosine * y, np.zeros_like(x)])
    return projection @ sky, projection @ tilt


def project(matrices, orientation):
    a, b = matrices
    return (a + np.cos(orientation.inclination) * b) @ orientation.as_vector()


def _triple(z, a, b, target):
    # Homogeneous solution of the three projected equations. No division
    # by the two-dimensional acceleration determinant is made.
    x, y, p = (a + z * b).T
    return np.array([target @ np.cross(y, p), target @ np.cross(p, x),
                     target @ np.cross(x, y)])


def inverse(matrices, target, projected_axis):
    """Bracket regular physical orientations matching the first three coordinates.

    Returns (solutions, warning). Tangencies and singular projections can
    make the count unreliable. A single return never establishes uniqueness.
    """
    a, b = (np.asarray(m, dtype=np.longdouble)[:3] for m in matrices)
    t = np.asarray(target, dtype=np.longdouble)[:3]
    if a.shape != (3, 3) or b.shape != a.shape or t.shape != (3,):
        raise ValueError("Expected three rows and three unknown scales")
    if projected_axis <= 0 or np.any(b[:, 2] != 0):
        raise ValueError("Invalid projected axis or inclination-dependent parallax factor")

    # The first two triple products are linear in z and the third is
    # quadratic. Interpolate these three small functions in extended precision.
    n0 = _triple(0, a, b, t)
    plus, minus = _triple(1, a, b, t), _triple(-1, a, b, t)
    n1 = (plus - minus) / 2
    n2 = (plus + minus) / 2 - n0
    n2[:2] = 0

    def homogeneous(z):
        return n0 + z * (n1 + z * n2)

    def squared(z):
        u, v, p = homogeneous(np.longdouble(z))
        return (1 - z*z) * (u*u + v*v) - (projected_axis * p)**2

    # Stationary points separate monotone pieces of the squared constraint.
    # Use that polynomial only for the partition. The root search below
    # is in inclination, with the unsquared physical amplitude.
    nodes = chebyshev.chebpts1(5)
    values = np.array([squared(z) for z in nodes])
    size = np.max(abs(values))
    if size == 0:
        return [], True
    coeff = chebyshev.chebfit(nodes, np.asarray(values / size, float), 4)
    stationary = chebyshev.chebroots(chebyshev.chebder(coeff))
    interior = [np.arccos(z.real) for z in stationary if abs(z.imag) < 1e-8 and abs(z.real) < 1]
    breaks = sorted([0.0, *interior, np.pi])

    def mismatch(i):
        angle = np.longdouble(i)
        x, y, pi = homogeneous(np.cos(angle))
        left, right = np.hypot(x, y) * np.sin(angle), projected_axis * abs(pi)
        return float((left - right) / max(left + right, np.longdouble(1e-290)))

    guesses = []
    warning = any(abs(mismatch(i)) < 1e-9 for i in interior)
    for lo, hi in zip(breaks, breaks[1:]):
        if mismatch(lo) * mismatch(hi) < 0:
            guesses.append(brentq(mismatch, lo, hi, xtol=1e-15, rtol=2e-15))
    guesses.extend(i for i in interior if abs(mismatch(i)) <= 1e-13)
    result = []
    for i in sorted(guesses):
        if i < 1e-6 - 2e-11 or i > np.pi - 1e-6 + 2e-11:
            continue
        design = np.asarray(a + np.cos(np.longdouble(i)) * b, float)
        try:
            x, y, parallax = np.linalg.solve(design, np.asarray(t, float))
        except np.linalg.LinAlgError:
            warning = True
            continue
        axis = np.hypot(x, y)
        if not (np.exp(-5)*(1-1e-9) <= parallax <= np.exp(9)*(1+1e-9)
                and np.exp(-10)*(1-1e-9) <= axis <= np.exp(9)*(1+1e-9)):
            continue
        sol = Orientation(i, np.arctan2(y, x) % TAU, axis, parallax)
        gap = abs(axis * np.sin(i) / (parallax * projected_axis) - 1)
        if gap > 1e-6 or np.max(abs(design @ sol.as_vector() - t)) > 1e-6:
            warning = True
            continue
        warning |= bool(np.linalg.cond(design) > 1e7)
        if any(sol.distance(k) < 1e-4 and abs(sol.axis/k.axis - 1) < 1e-5
               and abs(sol.parallax/k.parallax - 1) < 1e-5 for k in result):
            warning = True
            continue
        result.append(sol)
    return result, warning


def split_cost(residual, covariance):
    """Return the marginal three-coordinate cost and conditional derivative cost."""
    r, c = np.asarray(residual), np.asarray(covariance)
    np.linalg.cholesky(c)
    w = np.linalg.solve(c[:3, :3], c[:3, 3:]).T
    remaining = r[3:] - w @ r[:3]
    schur = c[3:, 3:] - w @ c[:3, 3:]
    return r[:3] @ np.linalg.solve(c[:3, :3], r[:3]), remaining @ np.linalg.solve(schur, remaining)


def phase_score(residuals, baseline_error, tolerance, limit):
    """Score phase rows, with the physical prediction in row zero and ties against it."""
    error = np.mean(np.abs(residuals), axis=1)
    if not np.isfinite(error).all() or not 0 < limit <= len(error):
        raise ValueError("Invalid phase grid or rank cutoff")
    rank = np.count_nonzero(error <= error[0] + 1e-8)
    return error[0], rank, bool(baseline_error - error[0] > tolerance and rank <= limit)


def self_test():
    # In this synthetic projection the two reflected inclinations have
    # identical first three coordinates and distinct derivative signals.
    curve = Curve(4.2, 0.23, 0.1, 0.3, 4.5)
    i = np.radians(40)
    s = Orientation(i, 1.2, 3.0 * curve.projected_axis / np.sin(i), 3.0)
    a = np.vstack([np.eye(3), np.zeros((2, 3))])
    b = np.vstack([np.zeros((3, 3)), np.eye(2, 3)])
    obs = project((a, b), s)
    roots, warning = inverse((a, b), obs, curve.projected_axis)
    assert not warning and len(roots) == 2
    np.testing.assert_allclose(roots[0].distance(roots[1]), 100.0, atol=1e-9)
    d = project((a, b), roots[1]) - obs
    np.testing.assert_allclose(d[:3], 0.0, atol=1e-12)
    cov = np.eye(5) + 0.2 * np.ones((5, 5))
    x, y = split_cost(d, cov)
    assert x < 1e-20 and y > 9
    d += np.array([0.2, 0.4, -0.2, 0.0, 0.0])
    np.testing.assert_allclose(sum(split_cost(d, cov)), d @ np.linalg.solve(cov, d))
    time = np.linspace(-1.5, 2.0, 50)
    rev = Curve(4.2, 0.23, 0.1, 0.3 + np.pi, 4.5)
    np.testing.assert_allclose(curve.plane(time)[2], -rev.plane(time)[2], atol=1e-12)
    tests = np.ones((128, 5))
    tests[:12] = 0.0
    assert phase_score(tests, 0.5, 1e-6, 12) == (0.0, 12, True)
    tests[12] = 0.0
    assert phase_score(tests, 0.5, 1e-6, 12) == (0.0, 13, False)


if __name__ == "__main__":
    self_test()
    print("Synthetic orientation, covariance, sign and rank checks passed.")
