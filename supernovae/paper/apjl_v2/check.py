"""Numerical checks and synthetic photometry for the ASASSN-15lh Letter.

Run independently of GaiaXPy using the projected responses in data/.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.special import log_ndtr

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return pd.read_csv(DATA / (name + '.csv'))


def spectral_check():
    response = np.load(DATA / 'samples.npz')
    cov = np.load(DATA / 'xp_bin_covariance.npz')
    px, bands, filters = map(read, ('xp_pixels','xp_bins','filter_projection'))
    summary = []
    for epoch in ('early','post','control'):
        sub = px[px.epoch == epoch]
        b = bands[bands.epoch == epoch]
        l = np.linalg.cholesky(response[epoch+'_cov'])
        def whiten(x):
            return solve_triangular(l, x, lower=True)
        y = whiten(sub.difference.to_numpy())
        design = whiten(response[epoch+'_design'])
        f = np.linalg.lstsq(design, y, rcond=None)[0]   # in 1e-19 W/m2/nm
        c = np.linalg.inv(design.T @ design)
        np.testing.assert_allclose(f, b.F_lambda_W_m2_nm * 1e19)
        np.testing.assert_allclose(c, cov[epoch] * 1e38)
        np.testing.assert_allclose(np.sum((y-design@f)**2), b.chi2.iloc[0])
        if epoch=='early':
            v = np.array([0,1,0,0,-1,0])
            print('Blue minus red in units of 1e-18', v@f/10, np.sqrt(v@c@v)/10)
        t = response['temperatures']
        ts = np.geomspace(t[0],t[-1],1601)
        def interp(x):
            return CubicSpline(np.log(t), x, axis=0)(np.log(ts))
        spectra = whiten(interp(response[epoch+'_planck']).T).T
        amplitudes = np.maximum(0, spectra@y / (spectra**2).sum(1))
        chi = ((y-amplitudes[:,None]*spectra)**2).sum(1)
        best = chi.argmin()
        profile = read('xp_profile')
        np.testing.assert_allclose(chi-chi.min(),profile[profile.epoch==epoch].delta,atol=1e-8)
        print(epoch, 'Planck fit', ts[best], amplitudes[best], chi[best], y@y-chi[best])
        for key in ('G','V'):
            weights = filters[key].to_numpy()
            zp = filters[key+'_zp'].iloc[0]
            flux = weights@f
            se = np.sqrt(weights@c@weights)
            if flux <= 0 or epoch=='control':
                continue
            mag = zp - 2.5*np.log10(flux)
            err = (2.5/np.log(10))*se/flux
            smooth = zp - 2.5*np.log10(interp(response[key])[best]*amplitudes[best])
            summary.append(dict(epoch=epoch,band=key,synthetic_mag=mag,
                                err_mag=err,planck_mag=smooth))
    table = pd.DataFrame(summary)
    print(table.to_string(index=False))
    return table


def rise_check(table):
    obs = read('early_data')
    host = read('early_host').iloc[0]
    g = read('g_epoch')
    before = g[g.g_mjd<57067].g_flux
    baseline = before.median()
    m = 1.4826*(before-baseline).abs().median()
    epoch = g[g.transit_id==30470500153837139].iloc[0]
    delta = epoch.g_flux - baseline
    np.testing.assert_allclose([baseline,m,delta], [host.host,host.host_mad,host.delta_g])
    ccd = read('early_ccd').dropna()
    weights = ccd.af_flux_error.to_numpy()**-2
    mean = np.average(ccd.af_flux,weights=weights)
    chi = np.sum(weights*(ccd.af_flux-mean)**2)
    assert len(ccd)==epoch.g_n_obs==8
    assert ccd.af_flux.min()>before.max()
    np.testing.assert_allclose(mean,epoch.g_flux,rtol=1.e-6)
    print('AF data span (s), mean and chi square',np.ptp(ccd.af_obs_time.to_numpy())*86400,mean,chi)
    print('G', baseline, m, delta, epoch.g_mag+2.5*np.log10(epoch.g_flux/delta))
    first = obs[(obs.band=='V')&~obs.limit].iloc[0]
    xp = table[(table.band=='V') & (table.epoch=='early')].iloc[0]
    dm = xp.synthetic_mag - (17-2.5*np.log10(first.flux))
    ratio = 10**(.4*dm)
    err = np.hypot(xp.err_mag,0.23)
    print('Delta t obs and rest',first.mjd-epoch.g_mjd,(first.mjd-epoch.g_mjd)/1.2326)
    print('Delta mag, error, flux ratio and error',dm,err,ratio,np.log(10)*.4*ratio*err)
    rows = []
    for sample in ['joint','V+XP','V+XP stack']:
        x = obs.copy()
        if sample != 'joint':
            x = x[(x.band=='V') | (x.mjd==epoch.g_mjd)].copy()
            flux = 10**(-.4*(xp.synthetic_mag-17))
            x.loc[x.band=='G',['band','flux','error']] = ['V',flux,flux*np.hypot(.4*np.log(10)*xp.err_mag,.05)]
            assert x.shape[0] == 18
        t = x.mjd.to_numpy() - 57100.
        y, e, limit, isg = [u.to_numpy() for u in (x.flux,x.error,x.limit,x.band=='G')]
        for round_peak in [False,True]:
            def residual(par):
                start,a,scale,d = par[:4]
                def light(day):
                    phase = np.clip((day-start)/(78.5-start),0,1)
                    y0 = phase**a * 10**(-.004*d*np.maximum(day-78.5,0))
                    return y0*np.exp(a*(1-phase)) if round_peak else y0
                curve = light(t)
                if sample.endswith('stack'):
                    # The dates May 4 through 11 span MJD [57146,57154).
                    # Use a continuous uniform average solely as a sensitivity test.
                    curve[np.isclose(t,first.mjd-57100)] = light(np.arange(46.005,54,.01)).mean()
                gscale, h = par[4:] if sample=='joint' else (0.,0.)
                mu = np.where(isg,gscale,scale)*curve+isg*h*host.host_se/2500
                return np.r_[(y[~limit]-mu[~limit])/e[~limit],h,
                            np.sqrt(-2*log_ndtr(3*(1-mu[limit]/y[limit])))]
            extra = [1.2,0.] if sample=='joint' else []
            low = [-40,.05,.01,0]+([.01,-8] if extra else [])
            high = [epoch.g_mjd-57100,8,5,6]+([5,8] if extra else [])
            solutions = [least_squares(residual,[day,a,1.,2.]+extra,bounds=(low,high),
                                       ftol=1.e-11,xtol=1.e-11,gtol=1.e-11)
                         for day,a in [(12,2.),(34,1.),(42,.3)]]
            fit = min(solutions,key=lambda z:z.cost)
            row = dict(sample=sample,shape='rounded' if round_peak else 'power',
                       t0=57100+fit.x[0],alpha=fit.x[1],deviance=2*fit.cost)
            if sample=='joint':
                ref = read('early_fits').set_index('case').loc['curved' if round_peak else 'joint']
                np.testing.assert_allclose([row[k] for k in ('t0','alpha','deviance')],
                                           [ref.t0,ref.alpha,ref.deviance],atol=1.e-4,rtol=1.e-7)
            rows.append(row)
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    return result


if __name__ == '__main__':
    syn = spectral_check()
    fits = rise_check(syn)
    syn.to_csv(DATA/'synthetic.csv',index=False)
    fits.to_csv(DATA/'timing_tests.csv',index=False)
