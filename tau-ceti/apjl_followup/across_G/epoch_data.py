"""Gaia DR4 epoch inputs. IDs are decimal strings throughout IO."""
import numpy as np
import pandas as pd

TAU = "2452378776434477184"
FLAGS = {TAU: ("Tau Ceti", 385.2), "6427464123776727168": ("Delta Pav", 379.9),
         "4683897617110115200": ("Beta Hyi", 377.7), "3288921720025503360": ("Tabit", 349.7),
         "5164120762333028736": ("Rana", 372.6)}
YEAR = 365.25
SEC = YEAR * 86400
PERIODS = (160., YEAR, 385.2, 642.)
MAS_RAD = 180 * 3.6e6 / np.pi


def table(path, sid):
    d = pd.read_csv(path, dtype=dict(source_id=str, transit_id=str, solution_id=str))
    if set(d.source_id) != {sid} or d.transit_id.duplicated().any() or d.solution_id.nunique() != 1:
        raise ValueError(f"Bad source, duplicate transit or mixed solutions in {path}")
    return d.set_index("transit_id")


def vector(s):
    special = {"true": 1, "false": 0, "null": np.nan}
    return np.array([float(special.get(v.strip(), v)) for v in s.strip("()[]").split(",")])


def array(series, sm=True):
    values = np.stack([vector(s) for s in series])
    if values.shape[1] != 9 + int(sm):
        raise ValueError(f"Unexpected array length in {series.name}")
    return values[:, int(sm):]


def design(t, s, p):
    e, n = np.sin(s), np.cos(s)
    return np.stack([e, n, t*e, t*n, p + 0*t], axis=-1)


def orbit(t, x, days):
    phi = 2*np.pi*YEAR/days * t[..., None]
    return np.concatenate([x[..., :2]*np.cos(phi), x[..., :2]*np.sin(phi)], axis=-1)


def group_id(t):
    if np.any(np.diff(t) < 0):
        raise ValueError("Sort by time before assigning groups")
    return 1 + np.r_[0, np.cumsum(np.diff(t)*YEAR > 7)]


def median(values, mask):
    return np.nanmedian(np.where(mask, values, np.nan), axis=-1)


def solve(x, y):
    b, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Rank-deficient fit")
    return b


class Epochs:
    """Keep CCD geometry. Astrometric time is barycentric, matching uses Gaia time."""
    def __init__(self, path, sid=TAU, *, pilot=False, plx=0., rv=0.):
        d = table(path, sid)
        self.raw = len(d)
        time = array(d.obs_time_tcb)/1.e9/SEC - 7.5
        theta = np.deg2rad(array(d.scan_pos_angle))
        p = d.parallax_factor_al.to_numpy()[:, None]
        y = array(d.centroid_pos_al)
        err = array(d.centroid_pos_error_al)
        m = (array(d.used_by_agis_al) == 1) & np.isfinite(time+theta+p+y)
        if not (np.isfinite(err[m]) & (err[m] > 0)).all():
            raise ValueError("Invalid formal uncertainty on an accepted CCD")
        j = np.flatnonzero(m.sum(1) >= 5)
        j = j[np.argsort(median(time[j], m[j]))]
        self.d = d.iloc[j]
        self.mask = m[j]
        self.ids = self.d.index.to_numpy()
        tid = self.ids.astype(np.int64)
        self.fov = 1 + ((tid >> 15) & 3)
        self.row = (tid >> 12) & 7
        self.gaia = median(time[j], self.mask)
        self.groups = group_id(self.gaia)
        self.angle = median(theta[j], self.mask)
        self.p = p[j, 0]
        self.err = np.where(self.mask, err[j], np.inf)
        self.gate = array(self.d.gates)
        self.sat = (array(self.d.ccd_proc_flags).astype(int) & 256) != 0
        dt = self.d.obs_time_bary_corr.to_numpy()[:, None]/1.e9
        t = time[j] + (0 if pilot else dt/SEC)
        if sid == TAU:
            # Fixed perspective scale from the HD 10700 PEXO input.
            if plx == 0.:
                plx, rv = 273.8097, -16.597
        scale = 1 + plx/MAS_RAD * (rv/4.74047046*t - dt/499.004784)
        if pilot:
            scale = 1.
        self.t = np.where(self.mask, t, 0.)
        self.x = np.where(self.mask[..., None], design(t, theta[j], p[j])/np.expand_dims(scale, -1), 0.)
        self.time = median(t, self.mask)
        factor = 1. if pilot else 1 + plx/MAS_RAD * (rv/4.74047046*self.time - dt[:, 0]/499.004784)
        self.h = design(self.time, self.angle, self.p) / np.expand_dims(factor, -1)
        self.y = np.where(self.mask, y[j], 0.)
        if pilot and sid == TAU:
            self.y -= .5*self.t**2 * (self.x[..., :2] @ [-.01687, .00837])
        if not np.isfinite(self.x).all() or not np.isfinite(self.h).all():
            raise ValueError("Missing times or scan geometry")

    def reduce(self, train=None, omit=None):
        """The first CCD solution and its detrending use training visits only."""
        m = self.mask.copy()
        if omit is not None:
            m[:, omit-1] = False
        used = m if train is None else m & train[:, None]
        b = solve(self.x[used], self.y[used])
        r = self.y - self.x @ b
        w = np.where(m, self.err**-2, 0.)
        w /= w.sum(1, keepdims=True)
        return b, r, w, dict(median=median(r, m), weighted=(r*w).sum(1))


def images(folder, star):
    """Actual IPD clipped count (7 means >=7) and a separate bright-core proxy."""
    img = table(folder/'image.csv', TAU).loc[star.ids]
    if not np.array_equal(img.ccd_row, star.row) or not np.array_equal(array(img.gates), star.gate):
        raise ValueError("Image row or gate does not match astrometry")
    flags = np.stack([vector(s) for s in img.ccd_proc_flags]).astype(int)
    if flags.shape[1] != 20:
        raise ValueError("Expected two sets of SM and AF flags")
    sat = (flags[:, 11:] >> 3) & 7
    if not np.array_equal(sat[star.mask] > 0, star.sat[star.mask]):
        raise ValueError("Saturation flags disagree")
    na, nc = [array(col).astype(int) for col in (img.n_samp_al, img.n_samp_ac)]
    count = np.zeros_like(sat)
    asym = np.zeros_like(sat, dtype=float)
    for i, data in enumerate(img.af19_samples):
        values = vector(data)
        if len(values) != na[i] @ nc[i]:
            raise ValueError("Window layout mismatch")
        windows = np.split(values, np.cumsum(na[i]*nc[i])[:-1])
        for k in np.flatnonzero(star.mask[i]):
            w = windows[k].reshape(na[i, k], nc[i, k])
            if w.shape != (18, 6 if k == 0 else 12) or not np.isfinite(w).all():
                raise ValueError("Missing samples or unexpected bright window")
            core = w >= .98*w.max()
            count[i, k] = core.sum()
            asym[i, k] = (core[9:].sum() - core[:9].sum())/core.sum()
    return sat, count, asym


def inputs(folder):
    star = Epochs(folder/'astro.csv')
    ph = table(folder/'EPOCH_PHOTOMETRY.csv', TAU).loc[star.ids]
    ccd = table(folder/'EPOCH_PHOTOMETRY_CCD.csv', TAU).loc[star.ids]
    mag = array(ccd.af_mag, sm=False)
    sat, count, asym = images(folder, star)
    ipd = array(star.d.ipd_error_al)
    cov = dict(G=ph.g_mag.to_numpy(), AF=np.nanmedian(mag, 1), zeta=star.d.zeta.to_numpy(),
               fov=star.fov.astype(float), ipd=median(ipd, star.mask),
               core_count=np.where(star.mask, count, 0).sum(1)/star.mask.sum(1),
               core_asym=np.where(star.mask, asym, 0).sum(1)/star.mask.sum(1))
    return star, cov, dict(sat_code=sat, bright_samples=count, asymmetry=asym, mag=mag, ipd=ipd)
