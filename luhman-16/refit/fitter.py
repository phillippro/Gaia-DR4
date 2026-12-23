"""Python bindings for the joint model. The packed arrays also run on NumPy alone."""
import ctypes as ct
from pathlib import Path
from functools import lru_cache
import numpy as np

DIR = Path(__file__).resolve().parent
WIDTH, VAR, LL, NIT, STATUS = 28, slice(21, 25), 25, 26, 27
YEAR = 365.25
TARGET = 214.48
ARRAY = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
I, D = ct.c_int, ct.c_double


@lru_cache(None)
def library():
    lib = ct.CDLL(str(DIR / "engine.so"))
    lib.single.argtypes = [I, ARRAY, I, I, ARRAY, ARRAY, I, D, I, ARRAY, D]
    lib.single.restype = I
    return lib


def base_size(d):
    return 15+2*int(d['drift']) if (d['rows'][:, 0]==2).any() else 13


def fit(d, state=None, y=None, host=-1, period=TARGET, optimise=True, tol=1e-10):
    """Return model state, [residual, W_ii, W_ij, inlier, Jacobian], variance score."""
    n = len(d['y'])
    x = np.array(d['start'] if state is None else state, dtype='d', order='C', copy=True)
    y = np.ascontiguousarray(d['y'] if y is None else y, dtype='d')
    if x.shape != (WIDTH,) or y.shape != (n,) or d['rows'].shape != (n, 11):
        raise ValueError("Invalid input shapes")
    if host not in (-1, 0, 1) or period <= 0 or not np.isfinite(y).all():
        raise ValueError("Invalid data or model")
    m = base_size(d) + 4*(host >= 0)
    z = np.empty(n*(m+4)+4)
    code = library().single(n, d['rows'], int(d['drift']), int(d['independent']),
                            x, y, host, period, optimise, z, tol)
    if code or x[STATUS]:
        raise RuntimeError(f"Fit failed (code {code}, status {x[STATUS]})")
    return x, z[:-4].reshape(n, m+4), z[-4:]


def masses(p):
    # The outer orbit measures the total mass on each side, planet included.
    major = np.linalg.svd(p[9:13].reshape(2, 2), compute_uv=False)[0]
    total = (major / p[8])**3 / p[0]**2 * 1047.35
    return total*np.array([1., p[3]])/(1+p[3])


def scale(p, period):
    """Reflex semimajor axis in mas per Jupiter mass (dark companion)."""
    m = masses(p)
    return p[8]*((period / YEAR)**2*m/1047.35)**(1/3) / m


def precision(d, diagnostics):
    W = np.diag(diagnostics[:, 1])
    W[np.arange(len(W)), d['rows'][:, 1].astype(int)] += diagnostics[:, 2]
    return W


def hc2(d, diagnostics):
    """Block HC2 with the symmetric square root in whitened coordinates."""
    W = precision(d, diagnostics)
    J = diagnostics[:, 4:]
    cov = np.linalg.inv(J.T @ W @ J)
    adjusted = np.empty(len(J))
    leverage = np.empty(len(J))
    for b in np.unique(d['block']):
        k = np.flatnonzero(d['block'] == b)
        root = np.linalg.cholesky(W[np.ix_(k, k)]).T
        Z = root @ J[k]
        h = Z @ cov @ Z.T
        leverage[k] = np.diag(h)
        eig, Q = np.linalg.eigh(np.eye(len(k))-h)
        if eig.min() < 1e-6:
            raise ValueError("Block too influential")
        r = root @ diagnostics[k, 0]
        adjusted[k] = np.linalg.solve(root, Q @ ((Q.T @ r)/np.sqrt(eig)))
    return adjusted, leverage


def dispersed(d):
    """Second start from the independent solution with inflated extra variance."""
    x = d['start'].copy()
    x[VAR] = [1.5, 1.5, 0. if base_size(d)==13 else 1.5, 0. if d['independent'] else .3]
    return x


def scan(d, y, targets=(), keep=8, over=5, screen=False):
    """Blind search first. Return ranks, fitted states and every profiled peak."""
    y = np.ascontiguousarray(np.atleast_2d(y), dtype='d')
    ndraw, n = y.shape
    targets = np.asarray(targets, dtype='d', order='C').reshape(-1, 2)
    if (n != len(d['y']) or keep < 1 or over < 1 or not np.isfinite(y).all()
            or d['rows'].shape != (n, 11) or d['solution'].shape != (WIDTH,)
            or d['start'].shape != (WIDTH,)
            or not np.isin(targets[:, 0], [0, 1]).all() or not (targets[:, 1] > 0).all()):
        raise ValueError("Invalid scan input")
    nt = len(targets)
    width = 4+(2+nt)*WIDTH
    out = np.full((ndraw, width+8*keep), np.nan)
    span = np.ptp(d['rows'][:, 2])*YEAR
    nk = int(np.ceil(over*span*(.1-1/400)))+1 if screen else 0
    scores = np.empty((ndraw, 2, nk))
    lib = library()
    restarts = np.full((ndraw, 1+2*keep+nt), np.nan)
    lib.search.argtypes = [I, ARRAY, I, I, ARRAY, ARRAY, I, ARRAY, I, I, I, ARRAY,
                           ARRAY, ARRAY, I, ARRAY]
    lib.search.restype = I
    code = lib.search(n, d['rows'], int(d['drift']), int(d['independent']), d['solution'],
                      dispersed(d), ndraw, y, over, keep, nt, targets, out, scores, nk, restarts)
    if code:
        raise RuntimeError("Scan failed")
    states = out[:, 4:width].reshape(ndraw, 2+nt, WIDTH)
    peaks = out[:, width:].reshape(ndraw, 2, keep, 4)
    ans = dict(states=states, peaks=peaks, restarts=restarts, winner=out[:, :2].astype(int),
               slow=out[:, 2].astype(int), maxiter=out[:, 3].astype(int))
    if screen:
        ans.update(screen=scores, frequency=np.linspace(1/400, .1, nk))
    return ans
