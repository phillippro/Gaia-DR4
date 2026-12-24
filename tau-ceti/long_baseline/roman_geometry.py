"""Tau Ceti. Conditional phase and field coverage for the Roman coronagraph.

Use the same velocity/astrometry weights as imaging.py. These annuli are
geometric approximations to the nominal high-contrast regions, not full
detector boundaries. The instrument model is evaluated by roman_noise.py.
"""
import hashlib
import json
import numpy as np
import pandas as pd
from imaging import (DEST, RN, RE, EPOCH, TAU, SEED, sample, nominal, reflected,
                     quantiles, grid_ephemeris, save, lambert, axis, AU_M)

OUT = DEST / 'roman'
IN = OUT / 'inputs'
EXTERNAL = {
    '1995low.tab': 'https://atmos.nmsu.edu/pdsd/archive/data/eso-jsnu-spectrophotometer-4-v20/gbat_0001/data/1995low.tab',
    '1995low.lbl': 'https://atmos.nmsu.edu/pdsd/archive/data/eso-jsnu-spectrophotometer-4-v20/gbat_0001/data/1995low.lbl',
    'infraredneptune.txt': 'https://atmos.nmsu.edu/planetary_datasets/infraredneptune.txt'}
MODES = {
    'NFB1_HLC': (575, .15, .45),
    'WFB1_SPC': (575, .30, 1.00),
    'WFB4_SPC': (825, .45, 1.40),
    'WFB4_design': (825, .425, 1.448),
    'WFB2_design': (660, .34, 1.16)}
DATES = [2026.98, 2027., 2027.5, 2028., 2028.5, 2029., 2030., 2031., 2035.]


def verify_inputs():
    gh = json.loads((IN/'github.json').read_text())
    for f, entry in gh.items():
        data = (IN/f).read_bytes()
        assert hashlib.sha256(data).hexdigest() == entry['sha256'], f
        assert hashlib.sha1(('blob %d'%len(data)).encode()+bytes([0])+data).hexdigest() == entry['blob'], f
    data = {f: dict(url=url, sha256=hashlib.sha256((IN/f).read_bytes()).hexdigest())
            for f, url in EXTERNAL.items()}
    mf = IN/'spectrum.json'
    if mf.exists():
        assert json.loads(mf.read_text()) == data
    else:
        mf.write_text(json.dumps(data, indent=2)+'\n')
    return len(gh)


def band_albedo(wl, year=1995, weight='bb', width=.10):
    """Top-hat passband in vacuum wavelength, weighted by stellar photon counts."""
    if year == 1995:
        assert 'NEPTUNE ALBEDO' in (IN/'1995low.lbl').read_text()
        x, y = np.loadtxt(IN/'1995low.tab', usecols=(0,6), unpack=True)
    elif year == 1993:
        x, y = np.loadtxt(IN/'infraredneptune.txt', skiprows=5, usecols=(0,3), unpack=True)
    else:
        raise ValueError(year)
    w = np.linspace(wl*(1.-width/2.), wl*(1.+width/2.), 2001)
    if w[0] < x.min() or w[-1] > x.max():
        raise ValueError('No spectrum for band')
    if weight == 'bb':
        flux = w**(-4.)/np.expm1(14387768.77/5320./w)
    else:
        star = pd.read_csv(IN/'cgi_noise/data/Spectra/SPECTRA_ALL_BPGS.csv', comment='#')
        star = star[star.Wavelength_m.between(4.e-7, 9.9e-7)]
        assert np.all(np.diff(star.Wavelength_m) > 0.)
        flux = np.interp(w, star.Wavelength_m*1.e9, star[weight])*w
    integrate = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    return integrate(np.interp(w,x,y)*flux,w)/integrate(flux,w)


def photometry(ref):
    rows = []
    for wl in (575, 660, 730, 825):
        albedo = band_albedo(wl)
        f = reflected(1., ref['axis_au'], RN, albedo)
        rows.append(dict(wavelength=wl, Ag=albedo, old_spectrum=band_albedo(wl, 1993),
                         g5v=band_albedo(wl, weight='g5v'), k0v=band_albedo(wl, weight='k0v'),
                         quadrature=f/np.pi, full=f, max_12_20=reflected(1.,axis(12.,0.),RN,albedo),
                         grid_min=lambert(-np.sqrt(1.-ref['cos_i']**2))*f,
                         grid_max=lambert(np.sqrt(1.-ref['cos_i']**2))*f))
    return pd.DataFrame(rows)


def conditioned(s, phot, dates, detailed=False):
    rows=[]
    weights = s['w']
    u = s['u']
    freq = TAU/s['p']
    cf = (RN*RE/(AU_M*s['a']))**2
    h = np.sqrt(1.-u*u)
    for t in dates:
        mu = -h*np.sin(freq*(t-EPOCH)+s['phi'])
        rho = s['theta']*np.sqrt(1.-mu**2)
        amplitude = cf * lambert(mu)
        for name,(wl, lo, hi) in MODES.items():
            ok = (rho >= lo) & (rho <= hi)
            norm = weights[ok].sum()
            c = amplitude[ok]*phot.loc[wl,'Ag']
            w = weights[ok]
            row=dict(year=t, mode=name, lo=lo, hi=hi, geometric=norm,
                     gibbous_in_field=w[mu[ok] > 0.].sum(), field_and_above_1e9=w[c >= 1.e-9].sum())
            if detailed:
                row.update(zip(('in_field_p10','in_field_p50','in_field_p90'), quantiles(c,w)))
            rows.append(row)
    return pd.DataFrame(rows)


def compare_reference():
    rows=[]
    for path in sorted((IN/'reference').glob('*.txt')):
        z = np.loadtxt(path.read_text().split('l/D contr lambda t_int_hr fpp SNR')[1].splitlines())
        assert z.shape == (100,6) and np.all(z[:,5]==5.)
        k = z[:, 1].argmin()
        x = z[:,0]*z[:,2]*1.e-9*206265./2.4
        rows.append(dict(curve=path.stem, wavelength=z[k,2], hours_or_floor=z[k,3],
                         pp=z[k,4], min_5sigma=z[k,1], rho_at_min=x[k], rho_lo=x[0], rho_hi=x[-1]))
    return pd.DataFrame(rows)


def run():
    n = verify_inputs()
    print('Verified', n, 'repository files and all spectra', flush=True)
    ref = nominal()
    phot = photometry(ref)
    save(OUT,'bands',phot)
    print(phot.to_string(index=False),flush=True)
    save(OUT,'reference_curves',compare_reference())
    tab = phot.set_index('wavelength')
    grid = pd.DataFrame(grid_ephemeris(ref, DATES))
    for wl in (575,660,825):
        grid['contrast_'+str(wl)] = reflected(np.cos(np.radians(grid.phase_deg)),
                                             ref['axis_au'], RN, tab.loc[wl,'Ag'])
    save(OUT,'grid',grid)
    draws = sample(power=20)
    results = conditioned(draws,tab,DATES,True)
    del draws
    save(OUT,'field',results)
    print(results.query("year==2027.5").to_string(index=False),flush=True)
    other = conditioned(sample(power=19,seed=SEED+1),tab,[2027.5,2028.,2031.,2035.])
    both = results.merge(other,on=['year','mode'])
    maxerr = abs(both.geometric_x-both.geometric_y).max()
    print('Maximum field fraction difference',maxerr,flush=True)
    assert maxerr < .006
    assert (results.field_and_above_1e9 == 0.).all()


if __name__ == '__main__':
    run()
