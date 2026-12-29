"""Graphite-only dust mass in SN 2015da echo examples.

Column densities scale with the assumed graphite density. Minima refer to
the discrete grid at 53.2 Mpc for specified marginal tolerances, dates and
heating. None of the inferred mass is assigned to the compact component.
"""
from examples import (DA, DAY, c, parsec, spectrum, np, pd, result, save, obs,
                      compact, library, minimize_nonnegative, csr_matrix, vstack,
                      SimpleNamespace, meanQ, lru_cache)
from examples_audit import forward

RHO = 2.2  # adopted solid density in g cm^-3
MSUN = 1.98847e33
N = 24  # equal solid-angle sectors


@lru_cache(None)
def mass_per_fraction(r_ld, size_um):
    """Solar masses per unit intercepted luminosity for isolated spheres."""
    # One grain absorbs a fraction pi*a^2*<Q>/(4*pi*r^2) of the source
    # luminosity. Its mass is (4*pi/3)*a^3*rho.
    q = spectrum('Gra', size_um)[2]
    r = r_ld * DAY * c * 100
    return (16 * np.pi / 3) * RHO * size_um * 1.e-4 * r ** 2 / (q * MSUN)


@lru_cache(None)
def opacity(size_um):
    """Alternate calculation using incident power per gram and finer quadrature."""
    return 3. * meanQ('Gra', size_um, 10000.) / (4. * RHO * size_um * 1.e-4)


def budget(z):
    assert set(z.material) == {'Gra'}
    total = sum(r.fraction * mass_per_fraction(r.r_ld, r.size_um) for r in z.itertuples())
    by_opacity = sum(4. * np.pi * (r.r_ld * DAY * c * 100.)**2 * r.fraction
                     / opacity(r.size_um) / MSUN for r in z.itertuples())
    np.testing.assert_allclose(total, by_opacity, rtol=1.e-4)
    large = sum(r.fraction * mass_per_fraction(r.r_ld, r.size_um)
                for r in z.itertuples() if r.size_um == 1.)
    return dict(mass_Msun=total, mass_1um=large, pc_min=z.r_ld.min()*DAY*c/parsec,
                pc_max=z.r_ld.max()*DAY*c/parsec)


def fit(meta, profiles, t, y, sigma, share, tol, peak):
    """Minimize intercepted graphite mass at a fixed per-band tolerance."""
    ix = meta.index[meta.material == 'Gra'].values
    assert set(meta.size_um.loc[ix]) == {.01, .1, 1.}
    F = profiles[ix].reshape(-1, y.size).T
    indices = np.repeat(ix, N)
    sectors = np.tile(np.arange(N), len(ix))
    cost = np.repeat([mass_per_fraction(meta.loc[i, 'r_ld'], meta.loc[i, 'size_um']) for i in ix], N)
    # Use all nonzero columns for this objective, including very cold grains.
    good = F.max(0) > 0.
    F, indices, sectors, cost = F[:, good], indices[good], sectors[good], cost[good]
    U = csr_matrix((np.ones(len(indices)), (sectors, np.arange(len(indices)))), shape=(N, len(indices)))
    C, fill, beta = compact(t, y, share)
    W = csr_matrix(F / sigma.ravel()[:, None])
    target = (y - C).ravel() / sigma.ravel()
    A = vstack([W, -W, U], format='csr')
    b = np.r_[target+tol, tol-target, np.full(N, .30/N)]
    solution = minimize_nonnegative(cost, A, b)
    x = solution.x
    nz = x > 1.e-11
    tab = meta.loc[indices[nz]].copy()
    tab['index'] = sectors[nz]
    tab['fraction'] = x[nz]
    tab['lo'] = tab.r_ld * 2 * tab['index'] / N
    tab['hi'] = tab.lo + 2 * tab.r_ld / N
    tab['mass_Msun'] = tab.fraction * cost[nz]
    flux = (F @ x).reshape(y.shape)
    norm = np.max(np.abs((flux + C - y) / sigma))
    assert norm < tol + .00001 and (U @ x).max()*N < .30001 and x.sum() + beta < 1.
    # Re-integrate the positive cells with the alternate Planck mean and time step.
    meta_check = SimpleNamespace(peak=peak, geometry=N, fill=fill, compact_energy=beta)
    echo, check_C = forward(meta_check, tab, t)
    np.testing.assert_allclose(C, check_C, atol=2.e-7)
    delta = np.max(np.abs((flux - echo) / sigma))
    assert delta < .015 and np.max(np.abs((echo + check_C - y) / sigma)) < tol + .015
    masses = budget(tab)
    np.testing.assert_allclose(masses['mass_Msun'], solution.fun, atol=1.e-7)
    return dict(share=share, cells=len(tab), echo_interception=x.sum(), compact_power=beta,
                max_residual=norm, check_change=delta, **masses), tab


def main():
    t, _, _, y, V = obs(.05, 'forced', 0.)
    sigma = np.sqrt(np.diag(V)).reshape(y.shape)
    md = result('example_models')
    cells = result('example_components')
    plotted = []
    for r in md.query('run in [36,40]').itertuples():
        z = cells[cells.run == r.run]
        plotted.append(dict(run=r.run, share=r.W1_target, **budget(z)))
    assert len(plotted) == 2
    print(save(plotted, 'echo_mass_plotted').round(5).to_string(index=False), flush=True)
    records, parts = [], []
    for nr, peak in [(48, 30.), (64, 30.), (48, 100.)]:
        meta, curves = library(t, nr=nr, peakday=peak)
        cases = [(19, .98)]
        if nr == 48 and peak == 30.:
            cases += [(7, .98), (12, .98), (15, .98), (19, 2.)]
        for nvis, tol in cases:
            keep = np.tile(np.arange(len(t)) < nvis, 2)
            for share in (0., .4):
                run = len(records)
                row, table = fit(meta, curves[:, :, keep], t[:nvis], y[:, :nvis], sigma[:, :nvis],
                                 share, tol, peak)
                records.append(dict(case=run, nr=nr, peak=peak, visits=nvis, last_day=t[nvis-1],
                                    tolerance=tol, **row))
                parts.append(table.assign(case=run))
                print('Graphite', nr, peak, nvis, tol, share, round(row['mass_Msun'], 6), flush=True)
    assert len(records) == 14
    for a, p in enumerate(plotted):
        assert records[a]['mass_Msun'] <= p['mass_Msun'] + 1.e-7
        assert records[a+2]['mass_Msun'] <= records[a+4]['mass_Msun'] <= records[a+6]['mass_Msun']
        assert records[a+6]['mass_Msun'] <= records[a]['mass_Msun']
        assert records[a+8]['mass_Msun'] <= records[a]['mass_Msun']
    save(records, 'echo_mass_grid')
    save(pd.concat(parts, ignore_index=True), 'echo_mass_components')


if __name__ == '__main__':
    main()
