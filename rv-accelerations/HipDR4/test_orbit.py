"""Independent numerical validation of corbit.Fit, without catalogue data.

Run after building corbit:
    OPENBLAS_NUM_THREADS=1 python test_orbit.py > test_orbit.txt

Synthetic, noiseless observations with heteroscedastic weights and free linear
parameters. Checks the implementation only. These are not recovery rates.
"""
from pathlib import Path
import hashlib
import numpy as np
from scipy.optimize import brentq
import corbit

TAU = 2 * np.pi
NAMES = ('logP', 'e', 'M0', 'log_a', 'inc', 'node', 'omega', 'K')
LO, HI = np.log([5., 50.])


def geometry():
    rng = np.random.default_rng(20261223)
    # Hipparcos and Gaia along-scan epochs, measurements by two spectrographs.
    nh, ng, nr, ns = 74, 96, 54, 40
    time = np.r_[rng.uniform(-27.85, -24.65, nh), rng.uniform(-2.83, 2.68, ng),
                 rng.uniform(-2.8, 2.56, nr), rng.uniform(-18., 4., ns)]
    na = nh + ng
    theta = rng.uniform(-np.pi, np.pi, na)
    obs = np.zeros((len(time), 4))
    obs[:, 0] = time
    err = np.r_[rng.uniform(.6, 1.1, nh), rng.uniform(.04, .10, ng),
                rng.uniform(.12, .32, nr), rng.uniform(.03, .05, ns)]
    obs[:na, 1] = np.sin(theta)
    obs[:na, 2] = np.cos(theta)
    obs[na:, 3] = 1
    obs[:, 1:] /= err[:, None]
    east, north, rv = obs[:, 1:].T
    nuisance = np.column_stack((east, north, east*time, north*time,
                                east*np.sin(TAU*time) + .3*north*np.cos(TAU*time),
                                rv*(np.arange(len(time)) < na+nr),
                                rv*(np.arange(len(time)) >= na+nr)))
    Q, _ = np.linalg.qr(nuisance, mode='reduced')
    noise_free_offset = nuisance @ np.array([1., -2., .24, -.48, .8, 17., 16.35])
    return obs, Q, noise_free_offset


def reference(obs, p):
    """Use scalar bracketing of Kepler's equation and true-anomaly identities."""
    t, w_east, w_north, w_rv = obs.T
    logP, e, phase, loga, inc, node, omega, K = p
    M = phase + TAU*t/np.exp(logP)
    E = np.array([brentq(lambda u: u-e*np.sin(u)-m, m-1., m+1.,
                         xtol=1.e-14, rtol=1.e-15) for m in M])
    true = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    radius = np.exp(loga)*(1-e*e)/(1+e*np.cos(true))
    arg = true + omega
    u = radius*np.cos(arg)
    v = radius*np.sin(arg)*np.cos(inc)
    east = u*np.sin(node) + v*np.cos(node)
    north = u*np.cos(node) - v*np.sin(node)
    velocity = K*(np.cos(arg) + e*np.cos(omega))
    return east*w_east + north*w_north + velocity*w_rv


def unit(P, e, phase, inc, node, omega, compress=False):
    obs, Q, offset = geometry()
    # Dark secondary, 20 pc, solar mass units, angular a1 in mas and K in km/s.
    m1, m2, parallax = 1.1, .04, 50.
    a1 = P**(2/3.) * m2 / (m1 + m2)**(2/3.)
    K = TAU*4.74047*a1/P * np.sin(inc)/np.sqrt(1-e*e)
    p = np.array([np.log(P), e, phase, np.log(parallax*a1), inc, node, omega, K])
    if compress:
        # Exercise the optional Hipparcos linear transform. A fixed thin matrix
        # mixes the first 74 epochs before projection, with unused rows zeroed.
        rng = np.random.default_rng(171)
        T = np.linalg.qr(rng.normal(size=(74,36)),mode='reduced')[0].T
        T *= np.linspace(.7,1.3,len(T))[:,None]
        def apply(values):
            v = values.copy()
            v[:74] = 0.
            v[:len(T)] = T @ values[:74]
            return v
        Q = np.linalg.qr(apply(Q),mode='reduced')[0]
    else:
        def apply(values):
            return values
    y = apply(reference(obs, p) + offset)
    fit = corbit.Fit(obs, Q, y)
    if compress:
        fit.compress(T)
    def residual(q):
        r = apply(reference(obs, q)) - y
        return r - Q @ (Q.T @ r)
    # At the true orbital grid point check both astrometric and RV improvements.
    rv = obs[:, 3] > 0
    signal = y - Q @ (Q.T @ y)
    za = np.sum(signal[~rv]**2)
    zr = np.sum(signal[rv]**2)
    g = fit.grid(p[None, :3])[0]
    np.testing.assert_allclose(g[8:], [za, zr, zr], rtol=1e-8, atol=1e-8)
    seed_err = np.linalg.norm(residual(g[:8]))
    assert seed_err < 1.e-6, seed_err
    # Evaluate away from the minimum and compare to centered differences of
    # the independent Python reference, including linear projection.
    x = p + np.array([.018, -.013, .07, -.08, .04, .12, -.15, .02])
    J = fit.deriv(x)
    value_err = np.max(abs(J[:, 0] - residual(x)))
    assert value_err < 1.e-8, value_err
    relative = []
    for j in range(len(x)):
        step = np.eye(8)[j] * 2.e-6
        fd = (residual(x+step)-residual(x-step)) / (4.e-6)
        relative.append(np.linalg.norm(fd - J[:, j+1])/max(np.linalg.norm(fd), 1.e-12))
    assert max(relative) < 2.e-6, relative
    # No true triple in the grid for nonlinear optimization.
    periods = np.geomspace(5., 50., 71)
    ecc = np.array([.05, .2, .35, .5, .65, .8])
    phases = np.arange(36)*TAU/36
    G = np.stack(np.meshgrid(np.log(periods), ecc, phases), axis=-1).reshape(-1, 3)
    assert not np.any(np.all(np.isclose(G, p[:3]), axis=1))
    S = fit.grid(G)
    idx = np.argsort(S[:, 8]+S[:, 10])[-32:]
    optimum = fit.opt(S[idx, :8], LO, HI, 140)
    sol = optimum[np.argmin(optimum[:, 8])]
    diff = sol[:8] - p
    diff[4:7] = np.arctan2(np.sin(diff[4:7]), np.cos(diff[4:7]))
    diff[2] = np.arctan2(np.sin(diff[2]), np.cos(diff[2]))
    assert np.max(abs(diff)) < 3.e-6, (p, sol, diff)
    assert sol[8] < 1.e-9, sol
    np.testing.assert_allclose(sol[8], np.linalg.norm(residual(sol[:8]))**2, atol=1.e-12)
    # Verify the equivalent negative-e, negative-K branch is canonicalized.
    alt = p.copy()
    alt[1] *= -1
    alt[2] += np.pi
    alt[5] += np.pi
    alt[6] += 2*np.pi
    alt[7] *= -1
    alt = fit.opt(alt[None, :], LO, HI, 8)[0]
    assert alt[1] >= 0 and alt[7] >= 0 and np.linalg.norm(residual(alt[:8])) < 1.e-6
    print(f'{P:6.2f}  {e:.2f}  {np.exp(sol[0]):12.8f}  {sol[1]:10.8f}  '
          f'{sol[7]:10.8f}  {sol[8]:9.2e}  {seed_err:9.2e}  {value_err:9.2e}  {max(relative):9.2e}')
    return relative


def dark_unit():
    """Check the companion-constrained branch if it has also been compiled."""
    try:
        import cdark
    except ImportError:
        print("Optional cdark numerical checks skipped (not built).")
        return
    obs, Q, offset = geometry()
    plx = 47.
    def physical(q):
        v = q.copy()
        v[7] = TAU*4.74047046*np.exp(v[3]-v[0])*abs(np.sin(v[4]))/plx/np.sqrt(1-v[1]**2)
        return v
    p = physical(np.array([np.log(15.9), .34, 4.55, np.log(8.63), 2.04, 1.7, 5.13, 0.]))
    y = reference(obs, p) + offset
    def residual(q):
        r = reference(obs, physical(q)) - y
        return r-Q@(Q.T@r)
    fit = cdark.Fit(obs, Q, y, plx)
    x = p + np.array([.012,.017,-.043,.05,.08,.13,-.07,.31])
    J = fit.deriv(x)
    delta = np.max(abs(J[:,0]-residual(x)))
    assert delta<1.e-8 and np.max(abs(J[:,8])) < 1.e-12
    relative = []
    for j in range(7):
        step = np.eye(8)[j] * 2.e-6
        fd = (residual(x+step)-residual(x-step))/(4.e-6)
        relative.append(np.linalg.norm(fd-J[:,j+1])/np.linalg.norm(fd))
    assert max(relative) < 2.e-6
    sol = fit.opt(x[None,:], LO, HI, 140)[0]
    assert sol[8] < 1.e-9 and np.linalg.norm(residual(sol[:8])) < 1.e-5
    np.testing.assert_allclose(sol[:8], p, atol=2.e-6, rtol=0.)
    print('PASS: cdark, seven free parameters and deterministic K, single perturbed start.')
    print(f'P_fit={np.exp(sol[0]):.8f} yr, K_fit={sol[7]:.8f} km/s, model_max={delta:.2e}, dJ_relmax={max(relative):.2e}')


if __name__ == '__main__':
    print('Synthetic noiseless code checks only, not catalogue results.')
    print('orbit.cpp SHA256', hashlib.sha256(Path(__file__).with_name('orbit.cpp').read_bytes()).hexdigest())
    print('AL = 74 + 96, RV = 54 + 40, nuisance parameters = 7, grid points = 15336')
    print('P_true  e_in  P_fit_yr      e_fit       K_km_s      chi_sq     seed_norm  model_max  dJ_relmax')
    cases = [(5., .33, .72, 1.03, .45, 2.1),
             (8.6, .72, 3.8, 2.01, 2.99, 1.83),
             (16.7, .22, 2.45, 1.1, 3.88, 5.48),
             (33.4, .47, 4.73, 2.15, .98, 4.4),
             (50., .51, .37, .85, 4.1, 5.4)]
    errs = np.array([unit(*case) for case in cases])
    if hasattr(corbit.Fit, 'compress'):
        print('Additional transformed case: 36 x 74 linear transform on Hipparcos rows')
        errs = np.vstack([errs, unit(*cases[2], compress=True)])
    print('Maximum relative Jacobian column error vs independent central differences')
    print(' '.join(f'{name}={v:.3e}' for name, v in zip(NAMES, np.max(errs, axis=0))))
    print('PASS: exact grid, independent model, eight Jacobian columns, blind grid + nonlinear fit, sign conventions.')
    dark_unit()
