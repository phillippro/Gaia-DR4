"""HD 4113 A along-scan model. Angles are in degrees, positions in mas, times in days."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.constants import au
from astropy.table import Table
from astropy.time import Time
from scipy.spatial import cKDTree

SOURCE = 5000774703569900800
URL = (f"https://gea.esac.esa.int/data-server/data?ID={SOURCE}&RELEASE=Gaia+DR4"
       "&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA")
INCL = np.arange(2, 180, 0.5)
NODE = np.arange(0, 360, 2)
REFERENCE = np.array([0, 0, 49.446, -114.16, 23.82, 0, 0, 0, 0, 0])


@dataclass(frozen=True)
class Orbit:
    period: float
    tp: float
    ecc: float
    omega: float  # stellar argument of periastron
    k: float

    def coordinates(self, jd):
        """Stellar orbital-plane coordinates in units of a_star, rotated by omega."""
        m = ((np.asarray(jd) - self.tp) / self.period + .5) % 1 * (2*np.pi) - np.pi
        E = np.where(m >= 0, np.pi, -np.pi)
        for _ in range(30):
            step = (E - self.ecc*np.sin(E) - m) / (1 - self.ecc*np.cos(E))
            E = E - step
            if np.max(abs(step)) < 1e-13:
                break
        else:
            raise ValueError("Kepler solver failed")
        z = np.cos(E) - self.ecc + 1j*np.sqrt(1 - self.ecc**2)*np.sin(E)
        return z * np.exp(1j*np.deg2rad(self.omega))

    def rv(self, jd):
        z = self.coordinates(jd)
        return self.k * (z.real/abs(z) + self.ecc*np.cos(np.deg2rad(self.omega)))

    def scale(self, plx=23.8484):
        return plx * self.k * self.period * 86400 * np.sqrt(1-self.ecc**2) / (2*np.pi*au.value)


PILOT = Orbit(526.5239, 2451145.390, .8999, -48.45, 89.16)
FENG = Orbit(526.5239, 2451145.390, .899, 319.514, 97.033)
CHEETHAM = Orbit(526.586, 2455500 - 97.575*526.586/360, .8999, -48.45, 89.16)
LITERAL_TP = Orbit(526.586, 2455642.738, .8999, -48.45, 89.16)
# Rounded maximum-likelihood elements from Cheetham et al. (2018), Table B.1.
# With stellar omega and positive receding RV, choose the stellar node so the
# *relative* position of C in 2016 lies to the northeast of A.
OUTER = Orbit(105*365.25, 2448695, .380, 203.9, 346)
OUTER_POLE = (91.3, 220.5)


def coefficients(inc, node):
    i, o = np.deg2rad(np.broadcast_arrays(inc, node))
    c, s = np.cos(o), np.sin(o)
    return np.stack([c, s, c*np.cos(i), s*np.cos(i)], axis=-1)/np.sin(i)[..., None]


GRID = coefficients(INCL[:, None], NODE[None, :])


@dataclass
class Transits:
    ids: np.ndarray
    day: np.ndarray
    angle: np.ndarray
    gates: np.ndarray
    counts: np.ndarray
    y: np.ndarray
    err: np.ndarray
    X: np.ndarray
    outer: np.ndarray
    jd_tcb: np.ndarray
    jd_tdb: np.ndarray
    sin_pa: np.ndarray
    cos_pa: np.ndarray
    weights: np.ndarray

    def basis(self, orbit=PILOT, *, legacy=True):
        jd = self.jd_tcb if legacy else self.jd_tdb
        z = orbit.coordinates(jd) * (.04488 if legacy else orbit.scale())
        s, c = self.sin_pa, self.cos_pa
        return self.weights @ np.column_stack([z.real*c, z.real*s, z.imag*s, -z.imag*c])

    @property
    def group(self):
        return np.cumsum(np.r_[False, np.diff(self.day) > 1.0])

    @property
    def year(self):
        return np.floor(2010 + self.day / 365.25).astype(int)

    def covariance(self, floor, shared=False):
        """floor in microarcseconds, all variance in mas^2."""
        blocks = np.equal.outer(self.group, self.group) if shared else np.eye(len(self.day))
        return np.diag(self.err**2) + (floor/1000)**2 * blocks


def read_epoch(path):
    d = Table.read(Path(path), format="votable")
    if not len(d) or set(d["source_id"]) != {SOURCE}:
        raise ValueError("Expected only HD 4113 A (Gaia DR4 source 5000774703569900800)")
    if len(set(d["transit_id"])) != len(d) or len(set(d["solution_id"])) != 1:
        raise ValueError("Duplicate transit or mixed Gaia solutions")
    if len(set(d["ra0"])) != 1 or len(set(d["dec0"])) != 1:
        raise ValueError("Multiple tangent points")
    masks = [np.ma.filled(v, False).astype(bool) for v in d["used_by_agis_al"]]
    rows = [k for k, use in enumerate(masks) if use.any()]
    if not rows:
        raise ValueError("No AL observations used by AGIS")
    counts = np.array([masks[k].sum() for k in rows])
    group = np.repeat(np.arange(len(rows)), counts)

    def col(name):
        values = d[name]
        if values.ndim == 1 and values.dtype.kind != "O":
            a = values[np.asarray(rows)[group]]
        else:
            a = np.ma.concatenate([values[k][masks[k]] for k in rows])
        if np.any(np.ma.getmaskarray(a)) or not np.all(np.isfinite(a)):
            raise ValueError(f"Invalid AGIS-selected CCD in {name}")
        return np.asarray(a, float)

    t = (col("obs_time_tcb") + col("obs_time_bary_corr")) / 86400e9
    jd = Time(2455197.5, t, format="jd", scale="tcb")
    x = t / 365.25 - 7.5
    u = np.deg2rad(col("scan_pos_angle"))
    s, c = np.sin(u), np.cos(u)
    X = np.column_stack([s, c, x*s, x*c, col("parallax_factor_al"), col("colour_factor_al"),
                         s*x*x/2, c*x*x/2, s*x**3/6, c*x**3/6])
    y = col("centroid_pos_al") - X @ REFERENCE
    err = col("centroid_pos_error_al")
    if np.any(err <= 0):
        raise ValueError("Nonpositive selected AL uncertainty")
    w = (np.arange(len(rows))[:, None] == group) / err**2
    sigma = w.sum(axis=1)**-.5
    w *= sigma[:, None]**2
    order = np.argsort(w @ t)
    w = w[order]
    angle = np.rad2deg(np.arctan2(w @ s, w @ c)) % 360
    gates = np.array(["+".join(map(str, np.unique(col_gates).astype(int))) for col_gates in
                      np.split(col("gates"), np.cumsum(counts)[:-1])])
    outer = OUTER.coordinates(jd.tdb.jd) * OUTER.scale()
    B = np.column_stack([outer.real*c, outer.real*s, outer.imag*s, -outer.imag*c])
    return Transits(np.asarray(d["transit_id"])[rows][order], w @ t, angle, gates[order],
                    counts[order], w @ y, sigma[order], w @ X, w @ B @ coefficients(*OUTER_POLE),
                    jd.jd, jd.tdb.jd, s, c, w)


class Search:
    """Exact GLS profile over the pilot grid, after projecting out linear terms."""

    def __init__(self, X, Z, covariance):
        self.X, self.Z = X, Z
        if len(X) <= X.shape[1]+4 or np.linalg.matrix_rank(np.c_[X, Z]) < X.shape[1]+4:
            raise ValueError("Insufficient independent scan geometry")
        W = np.linalg.solve(np.linalg.cholesky(covariance), np.eye(len(X)))
        Q, R = np.linalg.qr(W @ X)
        self.fit = np.linalg.solve(R, Q.T @ W)
        self.residual = W - Q @ (Q.T @ W)
        # Distances in these four coordinates give the exact change of chi-square.
        U, T = np.linalg.qr(self.residual @ Z)
        self.compress = U.T @ self.residual
        self.points = GRID @ T.T
        self.tree = None

    def profile(self, y):
        b = self.compress @ y
        chi = np.sum((self.points - b)**2, axis=2) - b @ b
        j, k = np.unravel_index(chi.argmin(), chi.shape)
        delta = chi.min(axis=1) - chi[j, k]
        model = self.Z @ GRID[j, k]
        beta = self.fit @ (y - model)
        resid = y - model - self.X @ beta
        null_chi = float(np.sum((self.residual @ y)**2))
        summary = dict(i_deg=float(INCL[j]), node_deg=float(NODE[k]), gain=float(-chi[j, k]),
                       null_chi2=null_chi, penalty_6p5=float(delta[INCL == 6.5][0]),
                       penalty_90=float(delta[INCL == 90][0]),
                       penalty_173p5=float(delta[INCL == 173.5][0]),
                       null_acc=(self.fit @ y)[6:8].tolist(), acc=beta[6:8].tolist())
        return summary, delta, resid

    def nearest(self, b, truth=None):
        """Query all nodes and inclinations without a trials x 64,080 allocation."""
        if self.tree is None:
            self.tree = cKDTree(self.points.reshape(-1, 4))
        d, idx = self.tree.query(b)
        j, k = np.unravel_index(idx, GRID.shape[:2])
        gain = np.sum(b*b, axis=-1) - d**2
        if truth is None:
            return gain, INCL[j], NODE[k]
        row, = np.flatnonzero(INCL == truth)
        fixed = cKDTree(self.points[row]).query(b)[0]
        return gain, INCL[j], NODE[k], fixed**2 - d**2
