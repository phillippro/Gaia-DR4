"""Response-folded photometry. cgs units, rest-frame radii, observer-frame fluxes."""
from measure import *
from astropy.io import fits
import gzip
from scipy.constants import sigma, h, k
from scipy.optimize import brentq,linprog
from scipy.interpolate import PchipInterpolator
from scipy.integrate import simpson

DAY=86400.
SIG=sigma*1e3
R0=1e16
D0=53.2
PEAK=6.2e43
def bb(w,T):
    """Rest wavelength in micron. cgs per steradian per Angstrom."""
    lm=w*1.e-6
    return 2*h*c*c*1.e-7/lm**5/np.expm1(np.minimum(680.,h*c/k/lm/np.asarray(T)[...,None]))
@lru_cache(None)
def filter_response(n,key):
    w,q,zp,_=filt(key)
    v=fits.getdata(IN/'alpha_lyr_stis_011.fits',1)
    vega=np.interp(w,v['WAVELENGTH'],v['FLUX'])
    z=SN[n][1]
    return w/1.e4/(1+z),q/(q@vega)*(zp*1.e3*np.pi*(R0/(D0*parsec*1e8))**2/(1+z))
@lru_cache(None)
def draine(mat):
    data=gzip.open(IN/(mat+'_81.gz'),'rt',encoding='latin-1').read().splitlines()
    ind=[i for i,line in enumerate(data) if 'radius(micron)' in line]
    assert len(ind)==81
    radii=np.array([float(data[i].split()[0]) for i in ind])
    arr=np.array([[[float(v) for v in s.split()[:2]] for s in data[i+2:i+243]][::-1] for i in ind])
    assert np.all(arr[:,:,0]==arr[0,:,0]) and np.all(arr[:,:,1]>0)
    return radii,arr[0,:,0],arr[:,:,1]
@lru_cache(None)
def cross(mat,a):
    d,w,q=draine(mat);idx=np.argmin(abs(d-a))
    assert abs(d[idx]-a)<.00001
    return PchipInterpolator(np.log(w),np.log(q[idx]),extrapolate=False)
def emissivity(w,mat='grey',a=.1,tau=1.):
    if mat=='grey':return np.ones_like(w)
    f=cross(mat,a)
    # Fixed column, no scattering, no covering correction. Tau at rest 4.6 microns.
    return -np.expm1(-tau*np.exp(f(np.log(w))-f(np.log(4.6))))
def unit(n,T,mat='grey',a=.1,tau=1.):
    out=[]
    for key in ['W1','W2']:
        w,q=filter_response(n,key)
        out.append(bb(w,T)@(q*emissivity(w,mat,a,tau)))
    return np.array(out)
@lru_cache(None)
def grid(n,mat='grey',a=.1,tau=1.):
    T=np.arange(100.,4501.,2.)
    u=unit(n,T,mat,a,tau)
    ratio=u[0]/u[1]
    assert np.all(np.diff(ratio)>0)
    return T,u,ratio
def invert(n,D,y,mat='grey',a=.1,tau=1.):
    ratio=y[0]/y[1]
    T,u,rat=grid(n,mat,a,tau)
    assert rat[0]<ratio<rat[-1],ratio
    t=brentq(lambda t:np.divide(*unit(n,t,mat,a,tau))-ratio,100.,4500.)
    r=R0*D/D0*np.sqrt(y[0]/unit(n,t,mat,a,tau)[0])
    assert np.allclose(unit(n,t,mat,a,tau)*(D0*r/(R0*D))**2,y)
    return t,r
def pub(n):
    q=read('infrared')
    q=q[(q.name==n)&q.band.isin(['W1','W2'])&(abs(q.mjd-58225.2)>.05)]
    tab=q.pivot(index='mjd',columns='band',values='mag')
    err=q.pivot(index='mjd',columns='band',values='mag_err')
    return [(phase(t,n),10**(-.4*r.values)*np.array([filt(k)[2]*1000 for k in ('W1','W2')]),
                    err.loc[t].values) for t,r in tab.iterrows()]
def radius(t,v):return t*DAY*v*1e5
def shock(t,v=3000.,m=.8):return radius(t,v)*(t/365.25)**(m-1.)/m
def meanQ(mat,a,T):
    if mat=='grey':return 1.
    w=np.geomspace(.001,1.e3,6001); f=cross(mat,a)
    x=h*c*1e6/k/T/w
    return 15/np.pi**4*simpson(x**4/np.expm1(np.minimum(680.,x))*np.exp(f(np.log(w))),x=np.log(w))
def rsub(D,temp,mat='grey',a=.1,star=10000.):
    return np.sqrt(PEAK*(D/D0)**2*meanQ(mat,a,star)/meanQ(mat,a,temp)/(16*np.pi*SIG*temp**4))
def w2max(n,t,D,flux,cap,vel,mat='grey',a=.1,tau=1.,validate=False):
    """Constrain any projected temperature mixture. Bound f2 with total f1 as an upper limit."""
    disk=(radius(t,vel)/R0*D0/D)**2
    x,y=unit(n,cap,mat,a,tau)*disk
    if x<=flux[0]:bound=y
    else:
        tstar=brentq(lambda x:unit(n,x,mat,a,tau)[0]*disk-flux[0],100.,cap)
        bound=unit(n,tstar,mat,a,tau)[1]*disk
    tg,u,_=grid(n,mat,a,tau)
    band=u[:,tg<=cap]*disk
    # Piecewise-linear chords of the color locus share the same concavity property.
    slopes=np.diff(band[1])/np.diff(band[0])
    assert (np.diff(slopes)<0).all()
    if validate:
        # Independent numerical program over mixtures, including an empty fraction.
        A=np.stack((band[0],np.ones_like(band[0])))
        b=np.array([flux[0],1.])
        # Dual LP, two nonnegative multipliers. Recover the emitting fractions
        # from marginal costs and require primal/dual agreement.
        choice=linprog(b,A_ub=-A.T,b_ub=-band[1],method='highs')
        assert choice.success and np.isclose(choice.fun,bound,rtol=5e-5)
        shares=-choice.ineqlin.marginals
        assert np.min(shares)>-1e-7 and np.max(A@shares-b)<1e-6
        assert np.isclose(shares@band[1],choice.fun,atol=1e-6)
    return x,y,bound
def main():
    series=[];cases=[];grains=[];subl=[];ratios=[]
    rng=np.random.default_rng(20261229)
    for n,(_,z,Dn,ebv,sid) in SN.items():
        for t,y,e in pub(n):
            if t<150:continue
            for D in ([D0,34.8] if n==DA else [Dn]):
                for f in (0.,.1,.2,.3):
                    f2=y[1]*(1-f)
                    w=grid(n)
                    if y[0]/f2>w[-1][-1]:continue
                    temp,r=invert(n,D,[y[0],f2])
                    series.append(dict(name=n,t=t,D=D,extra_W2=f,W1=y[0],W2=y[1],T=temp,R16=r/R0,
                              L43=4*np.pi*r*r*SIG*temp**4/1.e43,
                              R_inner16=radius(t,2300)/R0 if n==DA else np.nan,
                              R_sh16=shock(t)/R0 if n==DA else np.nan,
                              Rsub16=rsub(D,1800.)/R0 if n==DA else np.nan,
                              v_effective=r/(t*DAY*1e5),over1800=temp>1800))
            if not (n==DA and 518<t<519.):continue
            for D in [34.8,50.7,53.2]:
                for vel in (2100,2300,2500,3000,5000):
                    for cap in [1200,1400,1500,1600,1800,1900,2000]:
                        x,v,b=w2max(n,t,D,y,cap,vel,validate=vel==2300)
                        cases.append(dict(t=t,D=D,v=vel,Tmax=cap,W1cap=x,W2cap=v,W1fraction=x/y[0],W2fraction=v/y[1],
                                  W2grey=b/y[1],W2grey20=b/(.8*y[1]),critical_D2=D*np.sqrt(v/y[1])))
                for mat in ['Gra','Sil']:
                    for a in (.01,.1,1.):
                        for tau in (.1,1.,10.):
                            tc,rad=invert(n,D,y,mat,a,tau)
                            for cap in [1500.,1800.]:
                                x,v,b=w2max(n,t,D,y,cap,2300,mat,a,tau,validate=tau==1.)
                                grains.append(dict(D=D,mat=mat,a_um=a,tau46=tau,Tmax=cap,Tfit=tc,R16=rad/R0,over_cap=tc>cap,
                                              W1fraction=x/y[0],W2fraction=v/y[1],W2both=b/y[1]))
                for mat in ['grey','Gra','Sil']:
                    for a in ([1.] if mat=='grey' else [.01,.1,1.]):
                        for temp in [1500.,1800.]:
                            for star in [6000.,10000.,15000.]:
                                subl.append(dict(D=D,mat=mat,a_um=a,Tsub=temp,Tsource=star,Rsub16=rsub(D,temp,mat,a,star)/R0))
            for floor in [0.,.05,.1]:
                obs=y[:,None]*np.exp(SCALE*rng.normal(size=(2,50000))*np.hypot(e,floor)[:,None])
                for f in [0.,.2]:
                    color=obs[0]/((1-f)*obs[1])
                    tg,u,rgrid=grid(n)
                    use=(color<rgrid[-1])&(color>rgrid[0])
                    tmp=np.interp(color[use],rgrid,tg)
                    area=obs[0,use]/np.interp(tmp,tg,u[0])
                    lum=4*np.pi*SIG*area*R0**2*tmp**4/1e43
                    rec=dict(floor=floor,extra=f,retained=use.mean(),over1800=(color>np.interp(1800,tg,rgrid)).mean())
                    for key,a in [('T',tmp),('R16',np.sqrt(area)),('L43',lum)]:
                        for k,q in zip(['lo','med','hi'],np.percentile(a,[16,50,84])):rec[key+'_'+k]=q
                    ratios.append(rec)
    d=save(series,'radii');b=save(cases,'compact_limits');g=save(grains,'grain_limits');save(subl,'sublimation')
    save(ratios,'thermal_uncertainty')
    print(d.query("name=='SN2015da' and D==53.2 and (extra_W2==0 or (t>518 and t<519))").round(3).to_string(index=False))
    print(b.query('v==2300 and D!=50.7 and Tmax in [1500,1800]').round(3).to_string(index=False))
    print(g.query('D==53.2 and a_um==0.1 and tau46==1').round(3).to_string(index=False))
if __name__=='__main__':main()
