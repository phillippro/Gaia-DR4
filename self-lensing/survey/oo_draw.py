"""Draw the OpenOrbit v2.4 7D marginal in its native astrometric coordinates."""

import base64

import numpy as np

REF = 936.8747706403956  # J2017.5 TCB converted to BTJD via astropy.Time


def orbit(elements, w0):
    """P, e, phi, A, B, F, G -> P, e, i, omega, tp. Retain the nominal node."""
    p, e, phi, a, b, f, g = elements.T
    plus, minus = np.hypot(a + g, b - f), np.hypot(a - g, b + f)
    inc = np.degrees(2 * np.arctan2(np.sqrt(minus), np.sqrt(plus)))
    w = 0.5 * np.degrees(np.arctan2(b - f, a + g) - np.arctan2(b + f, a - g))
    w = w0 + (w - w0 + 90) % 180 - 90
    return np.column_stack([p, e, inc, w, REF + phi * p / (2 * np.pi)])


def draw(row, n, rng):
    """Draw local normal solutions. The caller rejects invalid orbits and mixes nodes."""
    # FITS CORRP05..11 in this order, marginalizing over position, parallax, PM.
    c = np.eye(7)
    c[np.tril_indices(7, -1)] = np.frombuffer(
        base64.b64decode(row.oo_corr), dtype=">f4"
    )
    c = c + c.T - np.eye(7)
    vals, vec = np.linalg.eigh(c)
    if vals[0] < -1.0e-5:
        raise ValueError("OpenOrbit correlation matrix is not PSD")
    scales = np.array([row.sP, row.se, row.sphi, row.sA, row.sB, row.sF, row.sG])
    center = np.array([row.P, row.e, row.phi, row.A, row.B, row.F, row.G])
    delta = (rng.standard_normal((n, 7)) * np.sqrt(vals.clip(0))) @ vec.T
    return orbit(center + scales * delta, row.w)
