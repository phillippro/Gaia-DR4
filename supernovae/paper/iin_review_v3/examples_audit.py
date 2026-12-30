"""Independent forward check of active cells at 0.125-day resolution.

This uses fixed trial cells from the fitted component table. Recompute equilibrium
and integrate the band intensities over delay, with different spectral quadrature,
temperature grid, normalization and time interpolation from the initial fit.
"""
from thermal import *
from scipy.integrate import cumulative_trapezoid

def light(t,peak):
    # Explicitly write the four branches, including a finite turn-on.
    L=np.zeros_like(t)
    u=9.59e49*(150*DAY)**(-.92)
    a=(t>0.)&(t<=peak);L[a]=PEAK*t[a]/peak
    a=(t>peak)&(t<=150.);L[a]=PEAK+(t[a]-peak)*(u-PEAK)/(150.-peak)
    a=(t>150.)&(t<=290.);L[a]=9.59e49*(t[a]*DAY)**(-.92)
    a=t>290.;L[a]=9.59e49*(290*DAY)**(-.92)*(t[a]/290.)**(-3.98)
    return L

@lru_cache(None)
def thermal_response(mat,a):
    T=np.geomspace(40.,2200.,951)
    if mat=='grey':
        q=np.ones_like(T);src=1.
    else:
        # Work in dimensionless photon energy x rather than log wavelength.
        x=np.geomspace(.37,70.,1501)
        w=h*c*1.e6/(k*np.r_[T,10000.][:,None]*x)
        # Interpolate the absorption curve on its native tabulation range.
        fn=cross(mat,a)
        Q=np.exp(fn(np.log(w)))
        # The missing Rayleigh-Jeans tail is included separately, down to lambda=1000 micron.
        h0=15/np.pi**4*simpson(x**3/np.expm1(x)*Q,x=x)
        xlo=h*c*1.e6/(k*np.r_[T,10000.][:,None]*999.999)
        xx=xlo+(.37-xlo)*np.linspace(0.,1.,51)
        w=h*c*1.e6/(k*np.r_[T,10000.][:,None]*xx)
        h0+=15/np.pi**4*simpson(xx**3/np.expm1(xx)*np.exp(fn(np.log(w))),x=xx)
        q=h0[:-1];src=h0[-1]
        assert np.isfinite(h0).all()
    temp=PchipInterpolator(np.log(q*T**4),np.log(T),extrapolate=False)
    U=[]
    for b in ('W1','W2'):
        w,v=filter_response(DA,b)
        Q=1. if mat=='grey' else np.exp(cross(mat,a)(np.log(w)))
        U.append(bb(w,T)@(Q*v))
    return src,temp,PchipInterpolator(np.log(T),np.log(U),axis=1)

def forward(meta,part,t):
    direct=light(t,meta.peak)
    s=np.arange(0.,np.ceil(t.max())+.125,.125)
    L=light(s,meta.peak)
    assert part.fraction.min()>=0.
    assert part.groupby('index').fraction.sum().max()*meta.geometry<.30001
    assert part.fraction.sum()+meta.compact_energy<1.
    pred=np.zeros((2,len(t)))
    for r in part.itertuples():
        src,Ts,Fl=thermal_response(r.material,r.size_um)
        radius_cm=r.r_ld*DAY*c*100.
        absorbed=L*src/(16.*np.pi*SIG*radius_cm**2)
        logtemp=Ts(np.log(np.maximum(1.e-60,absorbed)))
        good=np.isfinite(logtemp)
        assert good.sum()>0 and np.nanmax(np.exp(logtemp))<(1500.2 if r.material=='Sil' else 1800.2)
        # Effective absorbing area from the incident covering fraction and the
        # geometric radius. Convert grain area directly to observed band fluxes.
        scale=4*r.fraction*(radius_cm/R0)**2/src
        F=np.zeros((2,len(s)));F[:,good]=np.exp(Fl(logtemp[good]))*scale
        cumul=cumulative_trapezoid(F,s,initial=0.)
        for k1 in (0,1):
            x=np.interp(t-r.lo,s,cumul[k1],left=0.)
            y=np.interp(t-r.hi,s,cumul[k1],left=0.)
            pred[k1]+=(x-y)/(r.hi-r.lo)
    C=np.zeros_like(pred)
    if meta.fill>0.:
        assert meta.fill<=1.
        area=radius(t[2:],2300.)**2*meta.fill
        temp=(direct[2:]*meta.compact_energy/(4*np.pi*SIG*area))**.25
        assert abs(temp[0]-1800.)<.01 and np.all(np.diff(temp)<0)
        C[:,2:]=unit(DA,temp)*area/R0**2
    return pred,C

def main():
    df=result('example_models');comp=result('example_components');pred=result('example_curves')
    records=[]
    assert len(df)==60 and df.run.nunique()==60
    assert len(pred)==30*(12+38)
    for r in df.query('geometry in [12,24] and choice=="all"').itertuples():
        q=pred[pred.run==r.run]
        z=comp[comp.run==r.run]
        times=q[q.band=='W1'].t.values
        E,C=forward(r,z,times)
        np.testing.assert_allclose(C.ravel(),q.compact,atol=2e-7)
        d=np.abs(E.ravel()-q.echo.to_numpy())
        dev=np.abs(E.ravel()+C.ravel()-q.flux.to_numpy())/q.sigma.to_numpy()
        records.append(dict(run=r.run,table=r.table,mu=r.geometry,target=r.W1_target,n=len(q),max_mJy=d.max(),
             max_nsigma_change=np.max(d/q.sigma),max_nsigma=dev.max(),cover=z.fraction.sum(),Lfraction=r.compact_energy))
        assert max(d/q.sigma)<.015
        if r.geometry==24:
            assert dev.max()<1.,r.run
    assert len(records)==36
    print(save(records,'example_reintegration').round(6).to_string(index=False))
if __name__=='__main__':main()
