"""Build the HD 4113 observation matrix. The compiled evaluator holds one data set per process."""
import ctypes as ct
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

from frame import PERSPECTIVE, solution, tangent

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from joint import IMAGE_JD, MASS_RATIO, RHO, PA, SIG_R, SIG_T, load_rv
from orbit import read_epoch, REFERENCE

DIR = HERE.parent / "work" / "posterior"
EPOCH = DIR.parent / "epoch.xml"
CONFIG = DIR / "data_dir.txt"
ROOT = Path(
    os.getenv("HD4113_DATA")
    or (HERE / CONFIG.read_text().strip() if CONFIG.is_file() else DIR.parent / "inputs")
).expanduser()
GM = 39.476926408897626
NAMES = [
    "P_b",
    "Tp_b_minus_2451145",
    "e_b",
    "omega_b",
    "K_b",
    "cos_i_b",
    "node_b",
    "rho_AU",
    "PA",
    "depth_AU",
    "v_sky_r",
    "v_sky_t",
    "v_z",
    "m_C",
    "star",
    "J_C98",
    "J_C07",
    "J_MIKE",
    "J_Keck1",
    "J_Keck2",
    "J_PFS1",
    "J_PFS2",
    "J_Hip",
    "J_Gaia",
]


def data(root=ROOT, frame="local", rv_input=None, hipfile=None):
    rv, hashes = load_rv(root) if rv_input is None else rv_input
    hashes = dict(hashes)
    hipfile = root / "HD4113_hip2.abs" if hipfile is None else Path(hipfile)
    hipcat = DIR / "hipcat.csv"
    tie = solution(DIR / "controls.csv")
    for path in [hipfile, hipcat, EPOCH]:
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    d = read_epoch(EPOCH)
    ref = Table.read(EPOCH, format="votable")[0]
    h = np.genfromtxt(hipcat, delimiter=",", names=True)
    iad = np.loadtxt(hipfile, skiprows=1)
    _, orb, dt, pf, east, north, res, err = iad.T
    Xh = np.column_stack([east, north, dt * east, dt * north, pf])
    if (
        int(h["hip"]) != 3391
        or int(h["sn"]) != 5
        or len(res) != h["ntr"]
        or not np.all(np.isfinite(iad[:, 1:]))
        or not np.all(err > 0)
        or len(np.unique(iad[:, 1:], axis=0)) != len(iad)
        or np.max(abs(east ** 2 + north ** 2 - 1)) > 0.001
    ):
        raise ValueError("Check the HIP 3391 five-parameter reduction")
    checks = np.linalg.lstsq(Xh / err[:, None], res / err, rcond=None)[0]
    if abs(checks).max() > 0.01:
        raise ValueError("IAD do not reconstruct the catalogue solution")
    offset = np.array(
        tangent(h["ra"], h["dec"], ref["ra0"], ref["dec0"], h["pm_ra"], h["pm_de"]) + (h["plx"],)
    )
    correction = np.asarray(tie["hip_minus_dr4"])
    if frame == "raw":
        correction = np.zeros(5)
    elif frame != "local":
        raise ValueError(frame)
    # Times in the raw IAD are Julian years relative to J1991.25.
    hjd = 2451545 + (dt - 8.75) * 365.25
    yhip = res + Xh @ (offset - correction)
    t = dt - 26.25
    # Rectilinear perspective up to a tiny fixed fractional radial term.
    k = 5.063 * PERSPECTIVE * 23.84
    th = t / (1 + k * t)
    H = np.column_stack([east, north, th * east, th * north, pf, np.zeros_like(t), Xh])
    yhip -= H[:, :4] @ REFERENCE[:4]
    X = d.X[:, :6].copy()
    tg = d.day / 365.25 - 7.5
    X[:, 2:4] /= 1 + k * tg[:, None]
    yg = d.y + (d.X[:, :6] @ REFERENCE[:6] - X[:, :4] @ REFERENCE[:4])
    rows = []
    for era, group in enumerate(rv.values()):
        for jd, val, sig in group:
            rows.append([jd, 0, val, sig, era] + [0.0] * 11)
    for i in range(len(yg)):
        rows.append([d.weights[i] @ d.jd_tdb, 1, yg[i], d.err[i], d.group[i], *X[i], 0, 0, 0, 0, 0])
    for i in range(len(res)):
        rows.append([hjd[i], 2, yhip[i], err[i], orb[i], *H[i]])
    for jd, angle, r, sr, st in zip(IMAGE_JD, PA, RHO, SIG_R, SIG_T):
        s, c = np.sin(angle), np.cos(angle)
        rows.append([jd, 3, r, sr, 0, s, c] + [0.0] * 9)
        rows.append([jd, 3, 0, st, 0, c, -s] + [0.0] * 9)
    meta = dict(
        tie=tie,
        applied=correction.tolist(),
        input_sha256=hashes,
        hip_reconstruction=checks.tolist(),
        raw_hip_reference=offset.tolist(),
        n_hip=len(res),
        n_hip_orbits=len(set(orb)),
        n_gaia=len(yg),
        n_rv={key: len(group) for key, group in rv.items()},
    )
    return np.array(rows), meta, d


def seed():
    # Previous velocity + Gaia + SPHERE solution, converted to Cartesian Jacobi state.
    fit = json.loads((DIR.parent / "joint.json").read_text())["shared30"]["best"]
    from orbit import Orbit

    c = Orbit(**fit["C"])
    i, o = np.deg2rad([fit["i_C"], fit["node_C"]])
    mt = 1.05 + (fit["m_b_jup"] + fit["m_C_jup"]) / MASS_RATIO
    a = (GM * mt * (c.period / 365.25 / (2 * np.pi)) ** 2) ** (1 / 3)

    def rel(t):
        z = -a * c.coordinates(t)
        sky = (z.real + 1j * z.imag * np.cos(i)) * np.exp(1j * o)
        return np.array([sky.real, sky.imag, z.imag * np.sin(i)])

    r = rel(IMAGE_JD[1])
    v = (rel(IMAGE_JD[1] + 0.01) - rel(IMAGE_JD[1] - 0.01)) * 365.25 / 0.02
    pa = np.arctan2(r[1], r[0])
    vr, vt = np.array([[np.cos(pa), np.sin(pa)], [-np.sin(pa), np.cos(pa)]]) @ v[:2]
    b = fit["b"]
    return np.r_[
        b["period"],
        b["tp"] - 2451145,
        b["ecc"],
        np.deg2rad(b["omega"]),
        b["k"],
        np.cos(np.deg2rad(fit["i_b"])),
        np.deg2rad(fit["node_b"] - 360),
        np.linalg.norm(r[:2]),
        pa,
        r[2],
        vr,
        vt,
        v[2],
        fit["m_C_jup"],
        1.05,
        list(fit["jitters_mps"].values()),
        1.5,
        25.0,
    ]


class Model:
    # The compiled code has a single data buffer. Fail clearly if it was replaced.
    _active = None

    def __init__(self, arrays, shared=True, hip=True, inflate=1.0, state_jd=2457589.5,
                 *, library=None, image_covariance=None, colour_sigma=None, fixed_gaia_mas=None,
                 fit_ccd=False, variable_rv=False, gaia_reflex=1., rv_gp=False, rv_df=None):
        self.rows, self.meta, self.d = arrays
        self.rows = np.ascontiguousarray(self.rows, dtype=np.float64)
        if self.rows.ndim != 2 or self.rows.shape[1] != 16 or not np.isfinite(self.rows).all():
            raise ValueError("Expected a finite observation matrix with 16 columns")
        if not hip:
            self.rows = self.rows[self.rows[:, 1] != 2]
        self.shared = shared
        self.sd = np.ascontiguousarray(self.meta["tie"]["sigma"], dtype=np.float64) * inflate
        if self.sd.shape != (5,) or not np.all(np.isfinite(self.sd) & (self.sd > 0)):
            raise ValueError("Expected five positive frame uncertainties")
        self.variable_rv = variable_rv
        self.rv_gp = rv_gp
        self.rv_df = rv_df
        if rv_df is not None and (not variable_rv or rv_gp or not isinstance(rv_df,int) or rv_df<=2):
            raise ValueError("Student RV model requires variable RVs, finite variance and no GP")
        if rv_gp and (not variable_rv or np.any(np.diff(self.rows[self.rows[:,1]==0,0]) < 0)):
            raise ValueError("GP requires a merged velocity inventory in time order")
        self.nr = len(self.meta["n_rv"]) if variable_rv else 7
        if (not 1<=self.nr<=12 or not np.array_equal(
            np.unique(self.rows[self.rows[:, 1] == 0, 4]),np.arange(self.nr))):
            raise ValueError("Check RV group labels and number of groups")
        if np.any(self.rows[:, 3] <= 0) or np.any(np.diff(self.rows[self.rows[:, 1] == 1, 4]) < 0):
            raise ValueError("Check positive errors and the ordering of Gaia groups")
        self.lib = ct.CDLL(str(library if library is not None else DIR / "likelihood.so"))
        self.state_jd = state_jd
        self.lib.init_epoch.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int, ct.c_double]
        self.lib.batch.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_void_p]
        self.lib.init_epoch.restype = self.lib.batch.restype = None
        self.fit_ccd = fit_ccd
        self.batch = self.lib.batch25 if self.fit_ccd else self.lib.batch
        self.batch.argtypes = self.lib.batch.argtypes
        if variable_rv:
            if not fit_ccd:raise ValueError("Variable RV setup requires both Gaia noise terms")
            self.batch = self.lib.batch_gp if rv_gp else self.lib.batch_rv
            self.batch.argtypes = [ct.c_int]+self.lib.batch.argtypes
        if rv_df is not None:
            self.batch = self.lib.batch_student
            self.batch.argtypes = [ct.c_int,ct.c_int]+self.lib.batch.argtypes
        self.batch.restype = None
        Model._active = None
        self.lib.init_epoch(
            len(self.rows), self.rows.ctypes.data, self.sd.ctypes.data, int(shared), state_jd
        )
        self.image_covariance = image_covariance
        self.gaia_reflex = float(gaia_reflex)
        if not (0. <= self.gaia_reflex <= 1.):
            raise ValueError("Gaia reflex amplitude must be in [0, 1]")
        if self.gaia_reflex != 1.:
            self.lib.set_gaia_b.argtypes = [ct.c_double]
            self.lib.set_gaia_b.restype = None
            self.lib.set_gaia_b(self.gaia_reflex)
        self.colour_sigma = colour_sigma
        self.fixed_gaia_mas = fixed_gaia_mas
        if any(q is not None for q in (image_covariance, colour_sigma, fixed_gaia_mas)):
            self._set_calibration()
        Model._active = self

    def _set_calibration(self):
        rows = self.rows[self.rows[:, 1] == 3]
        n = 0
        invL = np.empty((0,0), dtype="d")
        y = np.empty(0, dtype="d")
        logdet = 0.
        if self.image_covariance is not None:
            n = len(rows)
            C = np.asarray(self.image_covariance,dtype="d")
            if C.shape!=(n,n) or not np.all(np.isfinite(C)) or not np.allclose(C,C.T,atol=1.e-14,rtol=1.e-12):
                raise ValueError("Image covariance needs a symmetric finite matrix in row order")
            if n and (np.any(rows[:,3]!=1.) or np.any(rows[:,7:]!=0.)):
                raise ValueError("Supply unwhitened astrometric projections and unit row scales")
            L = np.linalg.cholesky(C)
            invL = np.ascontiguousarray(np.linalg.inv(L))
            y = np.ascontiguousarray(invL @ rows[:,2])
            logdet = 2*np.log(np.diag(L)).sum()
        precision = 0.
        if self.colour_sigma is not None:
            if not np.isfinite(self.colour_sigma) or self.colour_sigma<=0:
                raise ValueError("Colour prior width must be positive")
            precision = 1./self.colour_sigma**2
        fixed = -1.
        if self.fixed_gaia_mas is not None:
            if not np.isfinite(self.fixed_gaia_mas) or self.fixed_gaia_mas<0:
                raise ValueError("Fixed Gaia jitter must be nonnegative")
            fixed = self.fixed_gaia_mas
        func=self.lib.init_calibration
        func.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_double,ct.c_double]
        func.restype=ct.c_int
        if func(n, invL.ctypes.data, y.ctypes.data, logdet, precision, fixed):
            raise ValueError("Unexpected number of imaging rows")

    def __call__(self, params, extra=False):
        if self is not Model._active:
            raise RuntimeError("A new model replaced this process's likelihood data")
        p = np.ascontiguousarray(np.atleast_2d(params), dtype="d")
        dim = 18+self.nr+2*self.rv_gp if self.variable_rv else (25 if self.fit_ccd else 24)
        if self.rv_df is not None:dim+=self.nr
        if p.ndim != 2 or p.shape[1] != dim:
            raise ValueError(f"Need N by {dim} parameters")
        v = np.empty(len(p))
        stride=159+2*self.nr if self.variable_rv else 159
        if self.rv_gp:
            stride=159+self.nr+self.nr**2
        info = np.full((len(p), stride), np.nan) if extra else None
        prefix=(len(p),self.nr) if self.variable_rv else (len(p),)
        if self.rv_df is not None:prefix=(*prefix,self.rv_df)
        self.batch(*prefix, p.ctypes.data, v.ctypes.data, info.ctypes.data if extra else None)
        return (v, info) if extra else v
