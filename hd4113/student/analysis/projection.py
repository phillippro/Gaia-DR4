"""Two Jacobi orbits projected to east and north. Only NumPy is needed."""
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
WORK = ROOT.parent / "calibration/work"
CASES = ("H", "L", "W")  # alternative data selections
FITS = CASES+("S",)  # S is a counterfactual, excluded from the forecast
MASS_RATIO = 1047.5655146604772  # solar / Jovian
FORECAST = 2461632.8271896173   # 2027-08-15 07:50 UTC, converted to JD TDB
QUANTILES = [.025, .16, .5, .84, .975]


def read(path):
    return json.loads(Path(path).read_text())


def folder(case):
    run = read(ROOT / "results/runs.json")[case]
    return WORK / "inference/samples" / run["name"]


def inputs(case):
    return read(folder(case) / "inputs.json")


def load_draws(case, step=1):
    with np.load(folder(case) / "joint_draws.npz", allow_pickle=False) as f:
        return {k: f[k][::step] for k in f.files}


def tilt(d):
    """Angle of the two angular momenta, in degrees."""
    ib, ic, delta = np.deg2rad([d["i_b"], d["i_C"], d["node_b"] - d["node_C"]])
    c = np.cos(ib)*np.cos(ic) + np.sin(ib)*np.sin(ic)*np.cos(delta)
    return np.rad2deg(np.arccos(np.clip(c, -1, 1)))


def orbit_en(d, body, dates):
    """Return the projected vector (east, north) in au. Shape (n_draw, n_date, 2).

    The inner argument of pericenter describes the stellar reflex. For b,
    this returns the vector opposite to the planet at the full relative scale.
    The outer argument describes C relative to the A+b barycenter.
    """
    def get(name):
        return d[name+"_"+body][:, None]

    t = np.atleast_1d(np.asarray(dates, float))
    period = get("P")*(365.25 if body == "C" else 1.)
    ecc = get("e")
    inc, peri, node = np.deg2rad([get("i"), get("omega"), get("node")])
    mean = ((t-get("Tp"))*(2*np.pi/period) + np.pi) % (2*np.pi) - np.pi
    # Start near apocenter to avoid unstable steps at high eccentricity.
    E = np.where(mean >= 0, np.pi, -np.pi)
    for _ in range(20):
        change = (E-ecc*np.sin(E)-mean)/(1-ecc*np.cos(E))
        E -= change
        if np.max(abs(change)) < 5e-13:
            break
    if np.max(abs(E-ecc*np.sin(E)-mean)) > 2e-12:
        raise ArithmeticError("Kepler solve failed")
    x = get("a")*(np.cos(E)-ecc)
    y = get("a")*np.sqrt(1-ecc*ecc)*np.sin(E)
    u = x*np.cos(peri)-y*np.sin(peri)
    v = (x*np.sin(peri)+y*np.cos(peri))*np.cos(inc)
    east = u*np.sin(node)+v*np.cos(node)
    north = u*np.cos(node)-v*np.sin(node)
    return np.stack([east, north], axis=-1)


def relative(d, dates):
    """C minus A in mas. The stellar reflex sign is essential at sub-mas precision."""
    f = d["m_b"] / (MASS_RATIO*d["star"] + d["m_b"])
    outer = orbit_en(d, "C", dates)
    host = f[:, None, None]*orbit_en(d, "b", dates)
    return (outer - host)*d["parallax"][:, None, None]


def polar(en):
    """Return separation in mas and PA in degrees, north through east."""
    return np.linalg.norm(en, axis=-1), np.rad2deg(np.arctan2(en[..., 0], en[..., 1])) % 360


def cartesian(rho, pa):
    a = np.deg2rad(pa)
    return np.stack([rho*np.sin(a), rho*np.cos(a)], axis=-1)


def wrapped(delta):
    return (delta+180.) % 360. - 180.


def sky_quantiles(en):
    """Central intervals of the latent position. No future measurement error."""
    rho, pa = polar(en)
    pa = pa.ravel()
    center = np.rad2deg(np.angle(np.exp(1j*np.deg2rad(pa)).mean())) % 360.
    values = [en[..., 0], en[..., 1], rho, center+wrapped(pa-center)]
    return {key:np.quantile(val, QUANTILES).tolist()
            for key, val in zip(["east_mas", "north_mas", "rho_mas", "pa_deg"], values)}
