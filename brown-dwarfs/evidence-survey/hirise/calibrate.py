"""Approximate wavelength scale from terrestrial lines in the on-star H1567 exposure.
No velocity of the off-axis object enters the fit. This checks feasibility only.
"""
from pathlib import Path
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
import numpy as np,sys,csv
from templates import D,C,save
def ref():
    with np.load(D/'reference.npz') as z:return dict(z)
def smooth(a,s=40.,axis=-1):
    return gaussian_filter1d(a,s,mode='nearest',axis=axis,truncate=3.4)
def norm(y,g,s=45.):
    g=g.astype(float);v=np.median(y[g>0.]) if np.any(g>0.) else 0.
    z=smooth(y*g,s)/np.maximum(.01,smooth(g,s))
    z=np.maximum(z,max(1.e-6,.1*v))
    return z
def skyfit(a,star,j):
    wave=a['wave0'][j]
    x=C*np.log(wave);sky=a['skyx']
    m=(sky>x.min()-140)&(sky<x.max()+140)
    y,e,g=star[j].astype(float);ok=(g>0)&(y>0)
    ok[:35]=False;ok[-35:]=False
    ok&=abs(y-median_filter(y,5))<.65*np.median(y)
    w=norm(y,ok,60.)
    u=y/w
    tt=np.linspace(-1.,1.,len(x));basis=np.stack([np.ones_like(tt),tt,2.*tt**2-1.],axis=1)
    ok&=(u<1.8)&(w>.1*np.median(w))
    s=sky[m];step=np.median(np.diff(s))
    water=np.maximum((a['wet'][m].astype(float)-a['dry'][m])/4.5,0.)
    gas=np.maximum(a['dry'][m]-.5*water,0.)
    def transmission(par):
        d,z,h=par
        return smooth(np.exp(-gas*d-water*z),h/step)
    tau=transmission([1.2,2.,1.2])
    def high(y):
        t=np.where(ok,y,0.)
        return t-smooth(t,6.)
    # Search broadly in relative velocity because the fibre feed differs
    # from the slit. A straight cross-correlation can be biased in weak orders.
    trial=np.arange(-88.,88.1,.65)
    test=np.interp(x[None,:]+trial[:,None],s,tau)
    score=np.sum(high(test-1.)*high(u-1.)/(1.+100.*high(u-1.)**2),axis=1)
    a0=trial[score.argmax()]
    if not np.isfinite(a0):raise ValueError(j)
    def pred(q):
        xs=x+basis@q[:3]
        return xs,np.interp(xs,s,transmission(q[3:]))
    def residual(q):
        xs,t=pred(q)
        return np.r_[high(u-t)[ok]/.03,(q[1:]-[0.,0.,1.2,2.,1.2])/[1.4,.70,.30,6.,.4]]
    q0=np.array([a0,0.,0.,1.2,2.,1.2])
    fit=least_squares(residual,q0,loss='soft_l1',bounds=([-110.,-6.,-3.,.4,.01,.64],[110.,6.,3.,3.,22.,2.3]),
                    x_scale=[1.,1.,1.,.2,1.,.2],max_nfev=50)
    q=fit.x;xs,t=pred(q);se=np.linalg.inv(fit.jac.T@fit.jac)[0,0]**.5
    av=high(u-1.)[ok];bv=high(t-1.)[ok]
    stat=dict(segment=j,det=j%3+1,order=j//3+2,initial=a0,shift=q[0],slope=q[1],curve=q[2],gas=q[3],water=q[4],width=q[5],
             nominal_se=se,r=np.corrcoef(av,bv)[0,1],rms=np.std(av-bv),n=sum(ok),deep=np.sum(ok&(t<.8)),success=fit.success)
    return np.stack([xs,t,ok,u]),stat
def process(tag):
    a=ref()
    with np.load(D/(tag+'.npz')) as z:star=z['star']
    rows=[];out=[]
    for j in range(21):
        q,r=skyfit(a,star,j)
        print(tag,j,' '.join('%.3f'%r[c] for c in ['initial','shift','slope','width','r','nominal_se']),r['deep'],flush=True)
        rows.append(r);out.append(q)
    save(tag+'_cal.csv',rows)
    np.savez_compressed(D/(tag+'_cal.npz'),data=np.stack(out))
if __name__=='__main__':
    for tag in sys.argv[1:]:process(tag)

