"""Tests of possible face-on companions and conditional geometry at fixed RV amplitude."""
import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc
from imaging import (OUT, DEST, ME, AU, TAU, YEARS, PERIODS, axis, nominal, SCENARIOS,
                     OWAS, IWA, FLOOR, accessible, reflected, lambert,
                     modes, read_matrix, reflex_au, sky_rv_basis, forecast, save)
from response import MJUP


def gaia_lower_bound(G, astar_mas, abs_cos_i):
    """Minimum possible Gaia PM departure bound. Free node, phase, either orientation.

    For a face-on orbit, the four coefficients of the star's sky motion
    equal H times a 2-D unit vector. Multiplying one orbital axis by abs(cos i)
    changes the Frobenius norm of the difference by exactly 1 - abs(cos i).
    The triangle inequality then bounds the size of the resulting anomaly.
    """
    minima = []
    for sign in (-1., 1.):
        H = np.array([[1., 0.], [0., 1.], [0., -sign], [sign, 0.]])
        minima.append(np.linalg.svd(G @ H, compute_uv=False)[-1])
    return astar_mas*max(0., min(minima) - np.linalg.norm(G, 2)*(1.-abs_cos_i))


def massive_test(ref):
    y, cv = modes(OUT)['field']
    meas = np.linalg.norm(y[2:])
    sigma = np.sqrt(np.linalg.eigvalsh(cv[2:, 2:])[-1])
    resp = read_matrix(OUT, 'Hip2')[:, 2:, :]
    rows = []
    for j in np.flatnonzero((PERIODS >= 12.) & (PERIODS <= 20.)):
        p = PERIODS[j]
        for m in (ref['mass_earth'], 60., 95., MJUP/ME):
            r = reflex_au(p, m)
            for K in (ref['K_mps'], 1.):
                sini = K * p / (TAU * AU * 1000. * r)
                if sini > 1.:
                    continue
                cosi = np.sqrt(1.-sini**2)
                floor = gaia_lower_bound(resp[j], r*ref['plx_mas'], cosi)
                rows.append(dict(period=p, mass_earth=m, K_max=K, tilt_max_deg=np.degrees(np.arcsin(sini)),
                                 pm_lower_mas_yr=floor, observed_mas_yr=meas, sigma_max=sigma,
                                 chi2_lower=max(0., (floor-meas)/sigma)**2))
    return rows


def fixed_velocity(ref, n=256):
    """Isotropic orientation at the fitted P, K, phase. Condition additionally on PM.

    Use equal-area midpoint quadrature. With fixed velocity the mass is solved
    for each inclination, with no additional abundance prior on the mass.
    """
    p = ref['years']
    j = np.argmin(abs(PERIODS-p))
    ugrid = (np.arange(n)+.5)*2./n-1.
    ogrid = (np.arange(n)+.5)*TAU/n
    u, node = [v.ravel() for v in np.meshgrid(ugrid, ogrid)]
    val = ref['K_mps']*p/(TAU*1000.*AU)
    mgrid = np.array([brentq(lambda m: reflex_au(p, m)*np.sqrt(1.-q*q)-val,
                             0., 1.e5) for q in ugrid])
    mass = np.tile(mgrid, n)
    phi = np.full_like(mass, ref['phase_rad'])
    pm, cv = modes(OUT)['field']
    R = read_matrix(OUT, 'Hip2')[j]
    B = sky_rv_basis(u, node, phi)
    sky = B[:, :4]*(reflex_au(p, mass)*ref['plx_mas'])[:, None]
    delta = sky @ R.T - pm
    w = np.exp(-.5*np.einsum('ij,jk,ik->i', delta, np.linalg.inv(cv), delta))
    a = axis(p, mass)
    return dict(p=np.full_like(u, p), u=u, node=node, mass=mass, a=a,
                theta=a*ref['plx_mas']/1000., phi=phi, w=w/w.sum())


def repeat_visits(ref, power=18):
    """Random initial phase at fixed period with correlated revisits of each orbit."""
    z = qmc.Sobol(d=2, scramble=True, seed=810235).random_base2(power)
    h = np.sqrt(1.-z[:, 0]**2)
    mu = -h[:, None] * np.sin(TAU*(z[:, 1, None]+np.array([0., 2., 4., 6.])/ref['years']))
    rho = ref['rho_max'] * np.sqrt(1.-mu**2)
    phase = lambert(mu)
    rows = []
    for name in ('neptune', 'neptune_r', 'sub_neptune', 'small'):
        cf = reflected(1., ref['axis_au'], *SCENARIOS[name])
        for outer in OWAS:
            good = (phase*cf >= FLOOR) & (rho >= IWA) & (rho <= outer)
            _, exact = accessible(ref['rho_max'], cf, IWA, outer, FLOOR)
            if abs(good[:, 0].mean()-exact) > .001:
                raise ValueError('Random visit disagrees with analytic fraction')
            rows.append(dict(scenario=name, iwa=IWA, owa=outer, contrast_floor=FLOOR,
                             single_exact=exact, single_sim=good[:, 0].mean(),
                             any_0_2=good[:, :2].any(axis=1).mean(),
                             any_0_4=good[:, [0, 2]].any(axis=1).mean(),
                             any_0_2_4=good[:, :3].any(axis=1).mean(),
                             any_0_2_4_6=good.any(axis=1).mean()))
    return rows


def run():
    ref = nominal()
    rows = massive_test(ref)
    save(DEST, 'massive_test', rows)
    save(DEST, 'revisits', repeat_visits(ref))
    sel = [x for x in rows if x['mass_earth'] > 300. and x['K_max'] < .4]
    print('One Jupiter, best period', min(sel, key=lambda r: abs(r['period']-ref['years'])))
    print('Weakest bound in period interval', min(sel, key=lambda r: r['chi2_lower']))
    s = fixed_velocity(ref)
    save(DEST, 'fixed_velocity', forecast(s, YEARS, 'fixed_velocity', detailed=True))


if __name__ == '__main__':
    run()
