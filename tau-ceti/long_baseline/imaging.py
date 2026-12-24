"""Direct imaging forecasts conditional on the local long-period Tau Ceti candidate.

Use the published fit summaries, or rerun local_rv.py and shared.py first.
The illustrative cuts on contrast and separation are not telescope sensitivities.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import qmc

from catalog import OUT, WORK, save
from motion import AU  # km/s per au/year
from response import MSTAR
from shared import modes, roots, read_matrix, design_matrix, directions, PERIODS

DEST = WORK / 'imaging'
RV = WORK / 'rv_long'
if not all((RV/name).is_file() for name in ('spectrum.tsv', 'joint.tsv')):
    RV = OUT / 'rv_long'  # aggregated fit coefficients for the four published scenarios
EPOCH = 2017.5
AU_M = 149597870700.
PC_M = AU_M * 648000 / np.pi
ME = 1. / 332946.05  # in solar masses
RE = 6371e3           # mean radius in m
RN = 24622e3 / RE     # mean Neptune radius in Earth radii
AG = 0.442            # illustrative V-band geometric albedo
AB = 0.290            # Bond albedo only for energy balance
LSTAR, RSTAR, TSTAR = .45, .793 * 6.957e8, 5320.
TAU = 2. * np.pi
SCENARIOS = {'small': (2., .30), 'sub_neptune': (3., .30), 'neptune': (RN, AG),
             'neptune_r': (RN, .307), 'neptune_i': (RN, .101),
             'darker': (RN, .15), 'larger': (6., .40)}
OWAS = (1., 1.44, 2.)
IWA, FLOOR = .1, 1.e-10
SEED = 810224
YEARS = np.unique(np.r_[2026.98, np.arange(2027., 2043.01, .25), 2045., 2050.])
KEY_YEARS = (2026.98, 2031., 2033., 2035., 2037., 2039., 2045., 2050.)


def read_inputs(variant='primary', model='OU_activity', trend='common'):
    d = pd.read_csv(RV / 'spectrum.tsv', sep='\t')
    z = d[(d.variant == variant) & (d.model == model) & d.with20 & (d.trend == trend)]
    np.testing.assert_allclose(z.years, PERIODS, rtol=0., atol=1.e-9)
    b = z[['cos', 'sin']].to_numpy()
    V = z[['c00', 'c01', 'c01', 'c11']].to_numpy().reshape(-1, 2, 2)
    inv = np.linalg.inv(V)
    gain = z.gain.to_numpy()
    np.testing.assert_allclose(np.einsum('ij,ijk,ik->i', b, inv, b), gain, rtol=1.e-7)
    row = pd.read_csv(OUT / 'solutions.tsv', sep='\t').set_index('label').loc['DR4']
    if row.epoch != EPOCH:
        raise ValueError('Check phase reference for the RV and astrometric projections')
    return row.plx, b, V, gain


def axis(period, mass):
    return np.cbrt((MSTAR + mass * ME) * period**2)


def reflex_au(period, mass):
    return axis(period, mass) * mass * ME / (MSTAR + mass * ME)


def mass_for_reflex(period, a_star):
    return brentq(lambda m: reflex_au(period, m) - a_star, 0., 1.e5)


def nominal():
    """Reconstruct the previous grid maximum and verify its gain independently."""
    plx, b, V, gain = read_inputs()
    prev = pd.read_csv(RV / 'joint.tsv', sep='\t').set_index('case').loc['field']
    j = np.argmin(abs(PERIODS - prev.best_grid_period))
    p = PERIODS[j]
    pm, cv = modes(OUT)['field']
    R = read_matrix(OUT, 'Hip2')
    F, T = roots(V), roots(cv)
    M = design_matrix(T @ R, F, PERIODS, plx)
    y = np.r_[T @ pm, F[j] @ b[j]]
    D = directions(5, 5)
    H = M[j] @ D
    beta = np.linalg.pinv(H) @ y
    improvement = y @ y - np.sum((y - (H @ beta[:, :, None])[:, :, 0])**2, axis=1)
    k = improvement.argmax()
    np.testing.assert_allclose([p, improvement[k]], [prev.best_grid_period, prev.grid_gain],
                               atol=1.e-8, rtol=0.)
    u = np.linalg.det(D[k, :4, 0].reshape(2, 2))
    node = np.arctan2(D[k, 1, 0], D[k, 0, 0])
    phi = np.arctan2(beta[k, 1], beta[k, 0])
    a_star = np.linalg.norm(beta[k]) / plx
    m = mass_for_reflex(p, a_star)
    a = axis(p, m)
    K = TAU * AU * 1.e3 * a_star * np.sqrt(1. - u**2) / p
    jrv = gain.argmax()
    krv = np.linalg.norm(b[jrv])
    return dict(years=p, plx_mas=plx, distance_pc=1000/plx, gain=improvement[k],
                phase_rad=phi, node_from_east_rad=node, cos_i=u,
                inclination_deg=np.degrees(np.arccos(u)),
                folded_i_deg=np.degrees(np.arccos(abs(u))), K_mps=K,
                mass_earth=m, min_mass_earth=mass_for_reflex(p, p*K/(TAU*AU*1.e3)),
                rv_only_period=PERIODS[jrv], rv_only_K=krv,
                rv_only_min_mass=mass_for_reflex(PERIODS[jrv], PERIODS[jrv]*krv/(TAU*AU*1.e3)),
                axis_au=a, star_mas=a_star*plx, rho_max=a*plx/1000,
                rho_min=a*plx*abs(u)/1000, null_search_p=prev.grid_p)


def sky_rv_basis(u, node, phase):
    """Star E,N cosine and sine terms and LOS velocity terms, in shared.py order."""
    c, s = np.cos(phase), np.sin(phase)
    C, S = np.cos(node), np.sin(node)
    h = np.sqrt(1.-u*u)
    return np.stack([C*c-S*u*s, S*c+C*u*s, -C*s-S*u*c, -S*s+C*u*c, h*c, -h*s], axis=-1)


def position(t, p, u, node, phi, theta):
    """Planet relative to star in arcsec and cos(star-planet-observer angle)."""
    arg = TAU*(t-EPOCH)/p + phi
    C, S = np.cos(node), np.sin(node)
    c, s = np.cos(arg), np.sin(arg)
    # Receding stellar RV = K cos(arg). At positive sin(arg) the planet
    # is closer to the observer than the star, hence a crescent.
    return -theta*(C*c-S*u*s), -theta*(S*c+C*u*s), -np.sqrt(1-u*u)*s


def lambert(mu):
    """mu is cos(alpha). Full phase at +1, quadrature at 0."""
    mu = np.clip(mu, -1., 1.)
    return (np.sqrt(1.-mu**2) + np.arccos(-mu)*mu) / np.pi


def reflected(mu, a, radius=RN, ag=AG):
    return ag * (radius * RE / (a * AU_M))**2 * lambert(mu)


def temperature(a):
    """Full redistribution, no internal luminosity."""
    return 278.3 * ((1.-AB)*LSTAR)**.25 / np.sqrt(a)


def bb_ujy(microns, kelvin, radius_m, pc):
    """Monochromatic flux density pi B_nu (R/d)^2, in microJy."""
    h, c, k = 6.62607015e-34, 299792458., 1.380649e-23
    nu = c/(microns*1.e-6)
    return np.pi * (radius_m/(pc*PC_M))**2 * (2.*h*nu**3/c**2) / np.expm1(h*nu/(k*kelvin)) * 1.e32


def accessible(theta, c_full, iwa=IWA, owa=2., floor=FLOOR):
    """Exact random view/phase fractions for a circular orbit. cos(alpha) is uniform."""
    if not 0. <= iwa <= owa or theta <= 0 or floor < 0 or c_full <= 0:
        raise ValueError('Bad working angles or fluxes')
    hi = np.sqrt(max(0., 1.-(iwa/theta)**2))
    lo = np.sqrt(max(0., 1.-(owa/theta)**2))
    if floor >= c_full:
        return hi-lo, 0.
    lim = brentq(lambda mu: lambert(mu) - floor/c_full, -1., 1.)
    # Bright and faint halves of the orbit at a common separation.
    overlap = max(0., hi - max(lo, lim)) + max(0., -lo - max(-hi, lim))
    return hi-lo, .5*overlap


def physical_tables(ref, dest):
    a, theta = ref['axis_au'], ref['rho_max']
    spar = np.sqrt(1.-ref['cos_i']**2)
    rows, cuts, thermal = [], [], []
    for model, (r, ag) in SCENARIOS.items():
        cf = reflected(1., a, r, ag)
        q = cf/np.pi
        rows.append(dict(scenario=model, radius_earth=r, geom_albedo=ag, quadrature=q,
                         delta_mag=-2.5*np.log10(q), full=cf, grid_min=cf*lambert(-spar),
                         grid_max=cf*lambert(spar), factor_to_zimpol=10**(-.4*18.2)/q))
        for owa in OWAS:
            for floor in (3.e-11, 1.e-10, 3.e-10, 1.e-9):
                f, obs = accessible(theta, cf, IWA, owa, floor)
                cuts.append(dict(scenario=model, iwa=IWA, owa=owa, contrast_floor=floor,
                                 angular_fraction=f, angular_and_bright=obs))
    for lam in (10., 11.2, 11.25, 15.5, 23., 25.5, 30.):
        star = bb_ujy(lam, TSTAR, RSTAR, ref['distance_pc'])
        for temp in (temperature(a), 100., 120., 150.):
            f = bb_ujy(lam, temp, RN*RE, ref['distance_pc'])
            thermal.append(dict(microns=lam, temperature_K=temp, flux_uJy=f,
                                host_Jy=star/1.e6, thermal_contrast=f/star))
    save(dest, 'nominal', [ref])
    save(dest, 'reflected', rows)
    save(dest, 'thermal', thermal)
    save(dest, 'random_phase', cuts)


def trial_indices(z, start=12., stop=20.):
    """Log-uniform bin weights on the original uneven search grid."""
    if not PERIODS[0] <= start < stop <= PERIODS[-1]:
        raise ValueError('Period window outside fitted range')
    idx = np.flatnonzero((PERIODS >= start) & (PERIODS <= stop))
    grid = np.log(PERIODS[idx])
    logp = np.log(start) + np.log(stop/start)*z
    return idx[np.searchsorted(.5*(grid[1:] + grid[:-1]), logp)]


def likelihood(plx, b, V, gain, idx, mass, u, node, phi, astrom='field'):
    """Relative joint log likelihood compared to zero reflex motion in both data sets."""
    p = PERIODS[idx]
    astar = reflex_au(p, mass)
    B = sky_rv_basis(u, node, phi)
    pred = B[:, 4:] * (TAU * AU * 1000. * astar / p)[:, None]
    # Profiled velocity gain includes the frequency-dependent height of the
    # best sinusoid, not an extra density factor for its fitted coefficients.
    delta = pred - b[idx]
    loss = np.einsum('ij,ijk,ik->i', delta, np.linalg.inv(V)[idx], delta)
    rv = .5*(gain[idx]-loss)
    if astrom is None:
        return rv
    y, cv = modes(OUT)[astrom]
    A = read_matrix(OUT, 'Hip1' if astrom == 'Hip1' else 'Hip2')
    sky = B[:, :4] * (astar*plx)[:, None]
    # Bound working memory for the repeated 4x4 matrices.
    residual = np.empty_like(sky)
    for start in range(0, len(idx), 32768):
        sl = slice(start, start+32768)
        residual[sl] = y - np.einsum('ijk,ik->ij', A[idx[sl]], sky[sl])
    inv = np.linalg.inv(cv)
    return rv + .5*(y @ inv @ y - np.einsum('ij,jk,ik->i', residual, inv, residual))


def sample(power=19, seed=SEED, astrom='field', variant='primary', trend='common',
           model='OU_activity', window=(12., 20.), mass_prior='log'):
    plx, b, V, gain = read_inputs(variant, model, trend)
    draws = qmc.Sobol(d=5, scramble=True, seed=seed).random_base2(power)
    idx = trial_indices(draws[:, 0], *window)
    mass = np.exp(draws[:, 1] * np.log(300.))
    u, node, phi = 2.*draws[:, 2]-1., TAU*draws[:, 3], TAU*draws[:, 4]
    logw = likelihood(plx, b, V, gain, idx, mass, u, node, phi, astrom)
    if mass_prior == 'linear':
        logw += np.log(mass)
    elif mass_prior != 'log':
        raise ValueError('Unsupported mass prior')
    weights = np.exp(logw - np.max(logw))
    weights /= weights.sum()
    p = PERIODS[idx]
    a = axis(p, mass)
    return dict(p=p, mass=mass, u=u, node=node, phi=phi, a=a, theta=a*plx/1000., w=weights)


def quantiles(x, w, prob=(.1, .5, .9)):
    ix = np.argsort(x)
    cw = np.cumsum(w[ix])
    return x[ix[np.searchsorted(cw, np.array(prob)*cw[-1])]]


def stats(s, label):
    w = s['w']
    result = dict(case=label, draws=len(w), weight_ess=1./np.sum(w**2),
                  fraction_gt_30=w[s['mass'] > 30.].sum(),
                  fraction_within_20deg=w[abs(s['u']) >= np.cos(np.deg2rad(20.))].sum())
    for name, x in [('years', s['p']), ('mass', s['mass']), ('axis', s['a']),
                    ('tilt', np.degrees(np.arccos(abs(s['u']))))]:
        for q, val in zip([10, 50, 90], quantiles(x, w)):
            result[name+'_p'+str(q)] = val
    return result


def forecast(s, years, label, detailed=False):
    """Weighted orbit fractions satisfying ideal cuts at specified epochs."""
    w = s['w']
    h = np.sqrt(1.-s['u']**2)
    omega = TAU/s['p']
    cf = reflected(1., s['a'])
    rows = []
    for t in years:
        mu = -h * np.sin(omega*(t-EPOCH) + s['phi'])
        rho = s['theta'] * np.sqrt(1.-mu**2)
        contrast = cf * lambert(mu)
        row = dict(case=label, year=t, outside_05=w[rho>.5].sum(), outside_10=w[rho>1.].sum(),
                   gibbous=w[mu>0].sum())
        if detailed:
            for name, x in [('rho', rho), ('contrast', contrast)]:
                for q, val in zip([10, 50, 90], quantiles(x, w)):
                    row[name+'_p'+str(q)] = val
        for owa, tag in zip(OWAS, ['100', '144', '200']):
            inside = (rho >= IWA) & (rho <= owa)
            row['field_'+tag] = w[inside].sum()
            for name in ('neptune', 'sub_neptune'):
                r, ag = SCENARIOS[name]
                scale = (r/RN)**2 * ag/AG
                row[name+'_'+tag] = w[inside & (contrast*scale >= FLOOR)].sum()
        rows.append(row)
    return rows


def grid_ephemeris(ref, years):
    """Illustrative offsets for this one maximizer only. PA east of north."""
    t = np.asarray(years)
    u = ref['cos_i']
    arg = TAU*(t-EPOCH)/ref['years'] + ref['phase_rad']
    east, north, mu = position(t, ref['years'], u, ref['node_from_east_rad'],
                               ref['phase_rad'], ref['rho_max'])
    return dict(year=t, east_arcsec=east, north_arcsec=north,
                pa_deg=np.degrees(np.arctan2(east, north)) % 360.,
                rho_arcsec=np.hypot(east, north), phase_deg=np.degrees(np.arccos(mu)),
                rv_mps=ref['K_mps']*np.cos(arg), contrast=reflected(mu, ref['axis_au']))


def run(dest=DEST, power=20):
    ref = nominal()
    physical_tables(ref, dest)
    save(dest, 'grid_orbit', grid_ephemeris(ref, YEARS))
    print('Grid orbit', ref, flush=True)
    info, check = [], []
    cases = [('default', {}), ('new_scramble', dict(seed=SEED+1)),
             ('narrow_14_18', dict(window=(14., 18.))),
             ('linear_mass', dict(mass_prior='linear')),
             ('rv_only', dict(astrom=None)), ('hip1', dict(astrom='Hip1')),
             ('hip2_formal', dict(astrom='Hip2')), ('no_trend', dict(trend='none')),
             ('no_activity', dict(model='OU')), ('drs', dict(variant='drs'))]
    for case, choices in cases:
        s = sample(power, **choices)
        info.append(stats(s, case))
        check.extend(forecast(s, KEY_YEARS, case))
        if case == 'default':
            save(dest, 'forecast', forecast(s, YEARS, case, detailed=True))
        print(case, round(info[-1]['weight_ess']), flush=True)
        del s
    save(dest, 'conditional', info)
    save(dest, 'sensitivity', check)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=DEST)
    parser.add_argument('--power', type=int, default=20, help='log2 of Sobol sample size for each case')
    args = parser.parse_args()
    run(args.out, args.power)
