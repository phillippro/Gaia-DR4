"""Convert unconstrained angular peaks to dynamical scale checks.
For fixed P bound the likelihood change of every eccentric dark orbit
with f <= 0.1, any phase and inclination, at the adopted mass scale.
"""
from geometry import *
from scipy.optimize import minimize_scalar
def diagnose(a,b,period,source):
    h=a.masks[b];t,u,v=a.t[h],a.u[h],a.v[h]
    mask=a.H[:,h];d=a.y;chi=d@d
    # An additive two-dimensional constant lies in the nuisance design.
    assert np.max(abs(mask@np.c_[u,v]))<1.e-8
    m=a.MB if b else a.MA
    def e(P):
        x=mask@spectral(t,u,v,np.array([1./P]))[0]
        B=np.linalg.lstsq(x,d,rcond=1.e-11)[0]
        return x,B,np.sum((x@B)**2)
    # Preserve the exact input frequency in tests of catalogued signals.
    if source=='max':
        df=(1./P0-1./P1)/(len(a.p)-1)
        low=max(1./period-df,1./P1);high=min(1./period+df,1./P0)
        z=minimize_scalar(lambda f:-e(1./f)[-1],bounds=(low,high),method='bounded',options={'xatol':1.e-11})
        p=1./z.x
        if e(p)[2]<e(period)[2]:p=period
    else:p=period
    x,B,q=e(p)
    alpha=np.linalg.svd(B.reshape(2,2),compute_uv=False)[0]
    scale=a.pi*((m/J)*(p/Y)**2)**(1./3)
    # The data are along-scan projections. After projecting out the
    # constant -e, |x_i| <= a_max * |scan_i|. With W the projector,
    # improvement = 2 d.Wx - |Wx|^2 <= 2 a_max sum |(W'd)_i| |scan_i|.
    # Cauchy also gives |Wx|^2 >= (d.Wx)^2 / chi.
    leverage=np.abs(mask.T@d)*np.hypot(u,v)
    root=min(.1*scale*leverage.sum(),chi)
    upper=2*root-root*root/chi
    qlower=(chi-np.sqrt(max(0.,chi*(chi-q))))/(scale*leverage.sum())
    # Validate the bound including eccentricity, rotation and parallax.
    rnd=qmc.Sobol(5,scramble=True,seed=5174+69*b).random_base2(9)
    dp=a.shape(rnd,np.full(len(rnd),p))[:,h]@mask.T*(.1*scale)
    test=np.max(2.*dp@d-(dp*dp).sum(axis=1))
    assert test<=upper+1.e-7
    return dict(key=a.key,setting=a.meta['setting'],body='AB'[b],source=source,Pgrid=period,period=p,delta=q,
        alpha=alpha,pi=a.pi,m_host_Mj=m,q_circular=alpha/scale,q_lower_gain=qlower,
        maximum_alpha=.1*scale,maximum_gain=upper,sim_best=test,signal_cannot_reach=int(upper<q-1.e-7),
        observed_mass_function=(alpha/a.pi)**3/(p/Y)**2)
def visits(i):
    k=KEYS[i]
    cases=['common','solo','angle']
    if k in NSS:cases+=['raw','raw-angle']
    items=[]
    for c in cases:
        a=Dual(k,c)
        y,p=a.scan(a.y[None])
        for j in range(2):items.append(diagnose(a,j,p[0,j],'max'))
        if k in NSS and c.startswith('raw'):
            j=int(NSS[k]['body']=='B')
            items.append(diagnose(a,j,float(NSS[k]['period']),'nss'))
    write(R/('limits_'+k+'.csv'),items);print(k,len(items),flush=True)
if __name__=='__main__':visits(int(sys.argv[1]))

