"""A separate sensitivity calculation for the selected dates.
At fixed phases sum the planar velocity vectors with the actual weights.
An isotropically oriented vector has a uniform line-of-sight component.
Convolve the projection with the Gaussian error in the contrast.
"""
from rv_program import R,D,read,table,setups,ndtr
import numpy as np,math,sys
P=600.;MB=16.2
def amplitudes(t,w,e,n):
    phase=(np.arange(n)+.5)/n
    M=math.tau*((phase[:,None]+(t[None,:]-59500.)/P+.5)%1.-.5)
    E=M+.85*e*np.sign(np.sin(M))
    for i in range(14):
        u=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
        E-=u
        if np.max(abs(u))<1.e-12:break
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-10
    basis=np.stack((-np.sin(E),np.sqrt(1.-e*e)*np.cos(E)),axis=-1)/(1.-e*np.cos(E))[:,:,None]
    a=(MB/1047.35*(P/365.25)**2)**(1./3.)/MB
    V=math.tau*a*149597870700./(P*86400.)
    r=V*np.linalg.norm(np.einsum('bvi,v->bi',basis,w),axis=1)
    if e==0.:np.testing.assert_allclose(r,V*abs(w@np.exp(1j*math.tau*t/P)),atol=1.e-8,rtol=0.)
    return r
def uniform_cdf(a,b):
    # E[Phi(a + b * U)], U uniform between -1 and 1
    F=lambda z:z*ndtr(z)+np.exp(-.5*z*z)/math.sqrt(2.*math.pi)
    assert b.min()>1.e-9
    return (F(a+b)-F(a-b))/(2.*b)
def build(write=False):
    cfg,choices,A,B,t,pack=setups()
    from scipy.special import roots_legendre
    x,wt=roots_legendre(384)
    data=read(R/'rv_short_power.csv')
    out=[];peak=0.
    for name in ('first','second','shared','split'):
        g=cfg[name];w=g['w']
        times=t[w!=0];co=w[w!=0];base=float(g['z'][A.index(0)])
        for e in (0.,.4,.75,.78,.8):
            r=amplitudes(times,co,e,2048)
            r2=amplitudes(times,co,e,1024)
            for row in data:
                if row['name']!=name:continue
                low,high,sd=[float(row[k])for k in ('L','U','sd')]
                a=(low-base)/sd;c=(base-high)/sd
                def power(x):
                    b=x/sd
                    return uniform_cdf(a,b)+uniform_cdf(c,b)
                y=power(r)
                err=abs(y.mean()-power(r2).mean())
                assert err<1.e-7,(e,err)
                v=(r[::113]/sd)[:,None]*x
                chk=(ndtr(a+v)+ndtr(c-v))@wt/2.
                delta=np.max(abs(chk-y[::113]))
                peak=max(peak,delta)
                assert delta<1.e-7 and min(y)>0. and max(y)<1.000001
                out.append(dict(name=name,sigma=row['sigma'],period=P,mass=1.,system=MB,e=e,base=base,
                                 phase_min=np.min(y),phase_median=np.median(y),phase_max=np.max(y),
                                 isotropic=np.mean(y),minimum_example=row['least'],quadrature=err,orientation=delta))
    assert len(out)==180
    table('rv_short_orientation',out,write)
    print('Isotropic and phase-averaged controls',len(out),'max angular error',peak)
if __name__=='__main__':build('--write'in sys.argv)
