"""Conditional tests for the ASASSN-15lh Letter. See README.md for assumptions.

This deliberately keeps the spectral consistency region and temporal likelihood
separate. G and XP see the same host on the same scan. No posterior engine odds
or joint significance can be obtained from this diagnostic.
"""
import numpy as np
import pandas as pd
from scipy.constants import h, c, k, parsec, sigma
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.special import log_ndtr
from check import DATA, read

Z = .2326
DL = 1171.e6*parsec                       # m, as adopted by Dong et al.
TG = float(read('early_host').iloc[0].early_mjd)
XP_THRESHOLD = 5.99                       # joint T and flux tolerance
SHAPES = ('power','rounded','quadratic','rounded2')


def physical(temp, amp):
    """Effective blackbody radius in cm and bolometric luminosity in erg/s.

    amp is the foreground-corrected flux density at observed 550 nm, expressed
    in units of 1e-19 W m^-2 nm^-1. B_lambda is evaluated per rest-frame metre.
    """
    lam = 550.e-9/(1+Z)
    planck = 2*h*c**2/lam**5/np.expm1(h*c/(lam*k*temp))
    radius = DL*np.sqrt((1+Z)*amp*1.e-10/(np.pi*planck))
    lum = 4*np.pi*radius**2*sigma*temp**4
    return radius*100.,lum*1.e7


def spectra():
    raw = np.load(DATA/'samples.npz')
    px = read('xp_pixels').query("epoch=='early'")
    base = raw['early_cov']
    sky = np.zeros_like(base)
    for b in ['bp','rp']:
        sel = (px.band == b).to_numpy()
        sky[np.ix_(sel,sel)] = px[sel].sky_sigma.iloc[0]**2
    t = raw['temperatures']
    temps = np.unique(np.r_[np.geomspace(t[0],t[-1],1601),20000.,20000.+180*(57190.5-TG)])
    templates = CubicSpline(np.log(t),raw['early_planck'],axis=0)(np.log(temps))
    curves,limits,colors = [],[],[]
    for scenario,cov in [('nominal',base),('double_sky',base+3*sky)]:
        L = np.linalg.cholesky(cov)
        y = solve_triangular(L,px.difference.to_numpy(),lower=True)
        X = solve_triangular(L,templates.T,lower=True).T
        w = (X*X).sum(axis=1)
        a = np.maximum(0.,X@y/w)
        chi = np.sum((y-a[:,None]*X)**2,axis=1)
        delta = chi-chi.min()
        if scenario=='nominal':
            ref=read('xp_profile').query("epoch=='early'")
            np.testing.assert_allclose(np.interp(ref['T'],temps,delta),ref.delta,atol=1.e-7)
            np.testing.assert_allclose(np.interp(ref['T'],temps,a),ref.F550*1.e19)
        allowed = delta <= XP_THRESHOLD
        lo = np.maximum(0,a-np.sqrt(np.maximum(0,XP_THRESHOLD-delta)/w))
        hi = a+np.sqrt(np.maximum(0,XP_THRESHOLD-delta)/w)
        rlo,llo = physical(temps,lo)
        rhi,lhi = physical(temps,hi)
        radius,lum = physical(temps,a)
        # At fixed T both R and L increase in amplitude. The minimum radius
        # in the intersection must lie on the lower allowed amplitude edge.
        for cap in [2.2e45,2.4e45,4.8e45,1.e46,np.inf]:
            idx = np.flatnonzero(allowed & (llo<=cap))
            j = idx[np.argmin(rlo[idx])]
            limits.append(dict(scenario=scenario,lum_cap=cap,T=temps[j],F550=lo[j]*1.e-19,
                               min_radius_cm=rlo[j],actual_lum=llo[j],upper_grid=j==len(temps)-1))
        curves.append(pd.DataFrame(dict(scenario=scenario,T=temps,delta=delta,
            F550=a*1.e-19,radius_cm=radius,lum=lum,inside=allowed,
            min_radius_cm=np.where(allowed,rlo,np.nan),max_radius_cm=np.where(allowed,rhi,np.nan),
            min_lum=np.where(allowed,llo,np.nan),max_lum=np.where(allowed,lhi,np.nan))))
        # Two fixed-temperature examples following the linear-in-K and flat
        # prescriptions, not a marginalization over the Dong et al. priors.
        free_chi = np.zeros(len(temps))
        for b in ['bp','rp']:
            ix = (px.band==b).to_numpy()
            xx,yy=X[:,ix],y[ix]
            aa=np.maximum(0,xx@yy/(xx**2).sum(1))
            free_chi+=np.sum((yy-aa[:,None]*xx)**2,axis=1)
        for v in [20000.,20000.+180*(57190.5-TG)]:
            j=np.argmin(abs(temps-v))
            colors.append(dict(scenario=scenario,T=temps[j],delta=delta[j],
                              separate_arms_delta=free_chi[j]-free_chi.min(),
                              fitted_radius_cm=radius[j],lum=lum[j]))
    return pd.concat(curves),pd.DataFrame(limits),pd.DataFrame(colors)


def fit(data,name,peak=57178.5,min_age=0.,extra=False):
    """Use the original censored G+V likelihood, with optional onset bound."""
    obs = data.copy()
    G = (obs.band=='G').to_numpy()
    upper = obs.limit.to_numpy()
    y = obs.flux.to_numpy()
    err = obs.error.to_numpy()
    times = obs.mjd.to_numpy()
    se = float(read('early_host').host_se.iloc[0])/2500
    fixed = name in ('quadratic','rounded2')
    rounded = name in ('rounded','rounded2')
    vary_peak = peak is None
    def residual(par):
        age,av,ag,d,h0=par[:5]
        alpha=2. if fixed else par[5]
        tp=57178.5+par[-1] if vary_peak else peak
        x = np.clip((times-TG+age)/(tp-TG+age),0.,1.)
        shape = x**alpha*10.**(-.004*d*np.maximum(times-tp,0.))
        if rounded:
            shape *= np.exp(alpha*(1.-x))
        model = np.where(G,ag,av)*shape+G*h0*se
        penalties=[h0]
        if extra:
            f=par[-2] if vary_peak else par[-1]
            model[G&(times<tp)] = ag*shape[G&(times<tp)]*10**(-.4*.35*f)+h0*se
            penalties.append(f)
        return np.r_[(model[~upper]-y[~upper])/err[~upper],
                    np.sqrt(-2.*log_ndtr(3*(1-model[upper]/y[upper]))),penalties]
    low=[min_age,.01,.01,0.,-8.] + ([] if fixed else [.05]) + ([-6.] if extra else [])
    high=[TG-57060.,5.,5.,6.,8.] + ([] if fixed else [8.]) + ([6.] if extra else [])
    if vary_peak:
        low.append(-5.)
        high.append(5.)
    sols=[]
    for age,alpha,dp in [(.4,.5,0.),(6.,1.7,-3.),(19.,2.7,4.),(39.,5.,2.)]:
        start=[max(age,min_age+.001),1.2,1.5,2.,0.]+([] if fixed else [alpha])+([0.] if extra else [])
        if vary_peak:
            start.append(dp)
        sol=least_squares(residual,start,bounds=(low,high),xtol=1.e-10,gtol=1.e-10,ftol=1.e-10)
        if sol.success:
            sols.append(sol)
    best=min(sols,key=lambda s:s.cost)
    age=best.x[0]
    best_peak = 57178.5+best.x[-1] if vary_peak else peak
    return dict(shape=name,peak=best_peak,age_min=min_age,t0=TG-age,age=age,
                alpha=2. if fixed else best.x[5],deviance=2*best.cost,
                V_amp=best.x[1],G_amp=best.x[2],decline=best.x[3],
                host_pull=best.x[4],color_shift=.35*best.x[-2 if vary_peak else -1] if extra else 0.)


def compare(limits):
    obs=read('early_data')
    rows=[]
    def run(label,v=0.,cap=2.4e45,scenario='nominal',peak=57178.5,extra=False):
        r=limits.loc[(limits.scenario==scenario)&(limits.lum_cap==cap),'min_radius_cm'].item()
        min_age=(1+Z)*r/(v*1.e5*86400) if v else 0.
        results=[fit(obs,name,peak,min_age,extra) for name in SHAPES]
        for row in results:
            rows.append(dict(case=label,vmax=v,**row,delta_vs_power=row['deviance']-results[0]['deviance']))
    run('unrestricted')
    for v in (10000.,20000.,36000.,60000.):
        run('speed_'+str(int(v)),v)
    run('double_cap',36000.,4.8e45)
    run('double_sky',36000.,scenario='double_sky')
    for i in (-5,5):
        run('peak_'+str(i),peak=57178.5+i)
        run('speed_peak_'+str(i),36000.,peak=57178.5+i)
    run('color',extra=True)
    run('speed_color',36000.,extra=True)
    run('profile_peak',peak=None)
    run('speed_profile_peak',36000.,peak=None)
    run('profile_color',peak=None,extra=True)
    run('speed_profile_color',36000.,peak=None,extra=True)
    table=pd.DataFrame(rows)
    fits=read('early_fits').set_index('case')
    core=table[table.case=='unrestricted'].set_index('shape')
    for name,key in [('power','joint'),('rounded','curved'),('quadratic','alpha2')]:
        for col in ['deviance','t0','alpha']:
            np.testing.assert_allclose(core.at[name,col],fits.at[key,col],atol=.001,rtol=1.e-9)
    assert (table.age>=table.age_min-1.e-7).all()
    return table


if __name__=='__main__':
    curves,limits,colors=spectra()
    print(limits.to_string(index=False),flush=True)
    print(colors.to_string(index=False),flush=True)
    tab=compare(limits)
    print(tab.pivot(index='case',columns='shape',values='deviance').round(2).to_string())
    print(tab.head(4).to_string(index=False))
    for name,df in [('photosphere',curves),('radius_limits',limits),
                    ('color_models',colors),('model_comparison',tab)]:
        df.to_csv(DATA/(name+'.csv'),index=False)
