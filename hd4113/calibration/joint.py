"""Optional local two-Keplerian likelihood check. Requires team RV inputs."""
import argparse
import hashlib
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from astropy.constants import GM_sun, GM_jup
from scipy.optimize import least_squares

from orbit import (CHEETHAM, FENG, LITERAL_TP, OUTER, PILOT, REFERENCE, Orbit, read_epoch)

# Cheetham et al. 2018 Table 3. One reduction per date (IFS YH and IRDIS H2).
IMAGE_JD = np.array([2457303.5, 2457589.5])
RHO = np.array([513., 535.])
PA = np.deg2rad([41.2, 41.3])
SIG_R = np.array([6., 3.])
SIG_T = RHO * np.deg2rad([.6, .4])
MASS_RATIO = (GM_sun/GM_jup).value
RV_FILES = ("CORALIE98.dat", "CORALIE07.dat", "MIKE.vels", "KECK.vels", "PFS.vels")


def load_rv(folder):
    groups, hashes = {}, {}
    for fname in RV_FILES:
        path = folder / ("HD4113_" + fname)
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        data = np.loadtxt(path, usecols=(0, 1, 2), skiprows=1, ndmin=2)
        t, v, err = data.T
        if (not np.all(np.isfinite(data)) or np.any(err <= 0) or np.any(t < 2400000)
                or len(np.unique(t)) != len(t)):
            raise ValueError(f"Check BJD, velocities, errors and duplicate epochs in {path.name}")
        label = fname.split(".")[0]
        split = {"KECK": 2453237, "PFS": 2451545+18*365.25}.get(label)
        if split:
            groups[label+"_pre"] = data[t < split]
            groups[label+"_post"] = data[t >= split]
        else:
            groups[label] = data
    if min(map(len, groups.values())) < 2:
        raise ValueError("Too few RVs in a hardware era")
    return groups, hashes


def phase_check(groups):
    """Compare fixed templates after subtracting a separate quadratic per RV era."""
    results = {}
    for label, orbit in (("hybrid", PILOT), ("cheetham_M0", CHEETHAM),
                         ("literal_Tp", LITERAL_TP), ("feng", FENG)):
        sumsquares = 0.
        for t, v, _ in (g.T for g in groups.values()):
            x = (t-t.mean())/365.25
            y = v-orbit.rv(t)-OUTER.rv(t)
            A = np.column_stack([np.ones(len(t)), x, x*x])
            r = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
            sumsquares += r @ r
        results[label] = np.sqrt(sumsquares/sum(map(len, groups.values())))
    return results


def mass(orbit, inc, primary):
    """Solve the spectroscopic mass function, returning solar masses."""
    f = (orbit.period*86400 * (orbit.k*np.sqrt(1-orbit.ecc**2))**3 /
         (2*np.pi*GM_sun.value*np.sin(np.deg2rad(inc))**3))
    m = (f*primary**2)**(1/3)
    for _ in range(8):
        m -= (m**3/(primary+m)**2-f) * (primary+m)**3 / (m*m*(3*primary+m))
    return m


def sky(z, inc, node):
    """North + i east in AU, z = (a_star sin i) times rotated orbital coordinates."""
    i, o = np.deg2rad([inc, node])
    return (z.real + 1j*z.imag*np.cos(i))*np.exp(1j*o)/np.sin(i)


def unpack(p):
    b = Orbit(p[0], 2451145+p[1], p[2], p[3], p[4])
    c = Orbit(p[7]*365.25, 2450000+p[8], p[9], p[10], p[11])
    return b, c


class Joint:
    def __init__(self, d, groups, floor=30, shared=True, star=1.05, n_images=2):
        self.star = star
        self.n_images = n_images
        self.t, self.v, self.err = np.vstack(list(groups.values())).T
        self.era = np.repeat(np.arange(len(groups)), list(map(len, groups.values())))
        self.labels = list(groups)
        # Only the five astrometric terms and colour are linear. Parallax also
        # multiplies the sky orbits and the imaging predictions, all in AU.
        self.W = np.linalg.inv(np.linalg.cholesky(d.covariance(floor, shared)))
        self.A = self.W @ d.X[:, :6]
        self.y = self.W @ (d.y + d.X[:, :6] @ REFERENCE[:6])
        self.s, self.c = d.sin_pa, d.cos_pa
        self.weights = d.weights
        self.jd = np.r_[self.t, d.jd_tdb, IMAGE_JD]

    @lru_cache(maxsize=16)
    def coordinates(self, orbit):
        # A numerical Jacobian changes only one parameter at a time.
        return orbit.coordinates(self.jd)

    def evaluate(self, p, report=False):
        b, c = unpack(p)
        mb = mass(b, p[5], self.star)
        mc = mass(c, p[12], self.star+mb)
        dv = self.v.copy()
        pos = []
        for orbit, inc, node in [(b, p[5], p[6]), (c, p[12], p[13])]:
            z = self.coordinates(orbit)
            rv = z[:len(dv)]
            dv -= orbit.k*(rv.real/abs(rv) + orbit.ecc*np.cos(np.deg2rad(orbit.omega)))
            pos.append(sky(z[len(dv):]*orbit.scale(1), inc, node))
        variance = self.err**2 + p[14:][self.era]**2
        w = 1/variance
        offsets = np.bincount(self.era, w*dv)/np.bincount(self.era, w)
        rv_resid = (dv-offsets[self.era])/np.sqrt(variance)
        # Squared norm adds the log determinant relative to zero RV jitter.
        normalization = np.sqrt(np.log(variance/self.err**2))
        motion = (pos[0]+pos[1])[:-2]
        al = self.weights @ (motion.real*self.c + motion.imag*self.s)
        A = self.A.copy()
        A[:, 4] += self.W @ al
        # Jacobi hierarchy: C relative to inner barycentre, then subtract A's
        # inner displacement. Rotate to observed radial and tangential axes.
        rel = -pos[1][-2:]*(self.star+mb+mc)/mc - pos[0][-2:]
        rot = rel*np.exp(-1j*PA)
        imaging = np.zeros((2, 2, 6))
        imaging[:, 0, 4] = rot.real/SIG_R
        imaging[:, 1, 4] = rot.imag/SIG_T
        targets = np.column_stack([RHO/SIG_R, np.zeros(2)])
        design = np.vstack([A, imaging[:self.n_images].reshape(-1, 6)])
        data = np.r_[self.y, targets[:self.n_images].ravel()]
        linear = np.linalg.lstsq(design, data, rcond=None)[0]
        r = data - design @ linear
        residuals = np.r_[rv_resid, normalization, r]
        if not report:
            return residuals
        prediction = rel * linear[4]
        return dict(objective=residuals @ residuals, chi2_rv=rv_resid @ rv_resid,
                    chi2_gaia=r[:len(A)] @ r[:len(A)], chi2_images=r[len(A):] @ r[len(A):],
                    parallax_mas=linear[4], m_b_jup=mb*MASS_RATIO, m_C_jup=mc*MASS_RATIO,
                    i_b=p[5], node_b=p[6] % 360, i_C=p[12], node_C=p[13] % 360,
                    b=vars(b), C=vars(c), jitters_mps=dict(zip(self.labels, p[14:])),
                    predicted_sep_mas=abs(prediction).tolist(),
                    predicted_pa_deg=(np.angle(prediction, deg=True) % 360).tolist())

    def fit(self, inc, node, fixed=False, start=None, period_yr=None):
        n = len(self.labels)
        p = np.r_[526.58, -.1, .9, -48, 90, inc, node, 105, -1305, .38, 203.9, 346,
                  91.3, 220.5, np.full(n, 4.)]
        if start is not None:
            p = start.copy()
            p[5:7] = inc, node
        lo = np.r_[525, -10, .7, -90, 40, 1, -np.inf, 40, -10000, .01, 90, 80, 5,
                   -np.inf, np.zeros(n)]
        hi = np.r_[529, 10, .97, 0, 160, 179, np.inf, 6000, 4000, .989, 310, 900, 175,
                   np.inf, np.full(n, 60.)]
        free = np.ones(len(p), bool)
        free[5] = not fixed
        if period_yr is not None:
            # Keep a rough pericentre distance when moving between trial periods.
            p[9] = np.clip(1 - (1-p[9])*(p[7]/period_yr)**(2/3), .02, .98)
            p[7] = period_yr
            free[7] = False

        # Long periods approach a nearly fixed pericentre. Optimizing the two
        # original variables independently produces a very flat curved valley.
        # u is proportional to 1/a and v tends to a scaled pericentre as e -> 1.
        initial = p.copy()
        initial[7] = (105/p[7])**(2/3)
        initial[9] = -np.log(p[9])/initial[7]
        lo[7], hi[7] = (105/hi[7])**(2/3), (105/lo[7])**(2/3)
        lo[9], hi[9] = .1, 4.
        theta = initial.copy()

        def fun(q):
            theta[free] = q
            p[:] = theta
            p[7] = 105/theta[7]**1.5
            p[9] = np.exp(-theta[9]*theta[7])
            return self.evaluate(p)

        result = least_squares(fun, initial[free], bounds=(lo[free], hi[free]), x_scale="jac",
                               max_nfev=600, ftol=2e-8, xtol=1e-10)
        fun(result.x)
        if not result.success:
            raise RuntimeError(result.message)
        report = self.evaluate(p, report=True)
        report["nfev"] = result.nfev
        lower = np.isclose(theta, lo, atol=1e-5, rtol=1e-5)
        upper = np.isclose(theta, hi, atol=1e-5, rtol=1e-5)
        report["active_bounds"] = np.flatnonzero(free & (lower | upper)).tolist()
        return p, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rv-dir", required=True, type=Path)
    parser.add_argument("--epoch", type=Path, default=Path("work/epoch.xml"))
    parser.add_argument("--out", type=Path, default=Path("work/joint.json"))
    args = parser.parse_args()
    groups, hashes = load_rv(args.rv_dir)
    d = read_epoch(args.epoch)
    results = dict(input_sha256=hashes, epoch_sha256=hashlib.sha256(args.epoch.read_bytes()).hexdigest(),
                   n_rv={k:len(v) for k, v in groups.items()}, phase_rms_mps=phase_check(groups))
    print(results["phase_rms_mps"], flush=True)
    for name, settings in [("shared30", {}), ("independent30", dict(shared=False)),
                           ("independent60", dict(shared=False, floor=60)),
                           ("holdout2016", dict(n_images=1))]:
        print("Starting", name, flush=True)
        model = Joint(d, groups, **settings)
        fits = [model.fit(i, o) for i, o in [(34, -6), (146, 174), (146, -6), (34, 174)]]
        start, best = min(fits, key=lambda pair: pair[1]["objective"])
        case = dict(best=best, starts=[{k:r[k] for k in ("i_b","node_b","objective")} for _, r in fits])
        if name == "shared30":
            profile = []
            for years in [70, 85, 105, 150, 200, 300, 500, 1000, 2000, 5000]:
                _, r = model.fit(start[5], start[6], start=start, period_yr=years)
                profile.append(dict(period_yr=years, delta=r["objective"]-best["objective"],
                                    e_C=r["C"]["ecc"], m_C_jup=r["m_C_jup"], i_b=r["i_b"],
                                    i_C=r["i_C"], active_bounds=r["active_bounds"]))
            case["period_profile"] = profile
            print("Period scan", [(r["period_yr"], round(r["delta"], 3)) for r in profile], flush=True)
        if name != "holdout2016":
            for inc in (6.5, 90, 173.5):
                # Use the literature-scale outer seed for the second node start.
                options = [model.fit(inc, start[6], True, start)[1],
                           model.fit(inc, start[6]+180, True)[1]]
                constrained = min(options, key=lambda r: r["objective"])
                case[str(inc)] = dict(delta=constrained["objective"]-best["objective"],
                                      active_bounds=constrained["active_bounds"])
        results[name] = case
        args.out.parent.mkdir(exist_ok=True, parents=True)
        partial = args.out.with_suffix(".partial.json")
        partial.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
        print(name, best["i_b"], best["node_b"], best["m_b_jup"], best["m_C_jup"], flush=True)
    partial.replace(args.out)


if __name__ == "__main__":
    main()
