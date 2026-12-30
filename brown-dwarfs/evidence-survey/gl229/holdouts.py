"""How strongly do the re-extracted spectra constrain a common-mode orbit?

Sensitivity analysis only. Every series is evaluated alone. Each contains
either seven or nine visits. Never multiply those series, the two bands,
or the published velocities. Correlated systematics, flexible inter-season
offsets, and a freely fitted Ba:Bb mass ratio limit what can be learned.
The two-bin comparison and a mass-prior average are conditional diagnostics.
"""
import numpy as np,csv,sys
from scipy.special import logsumexp, log_ndtr
from scipy.stats import qmc
from pathlib import Path
D=Path(__file__).resolve().parent
def read(i):
    with open(D/('joint_%02d.csv'%i)) as file:r=list(csv.DictReader(file))
    assert [int(x['epoch']) for x in r]==list(range(9))
    a={k:np.array([float(x[k]) for x in r]) for k in ['mjd','common','drel','err','err_rel','cov']}
    a['label']=r[0]['name']
    return a
def save(fn,rows):
    with open(D/(fn+'.csv'),'w') as file:
        w=csv.DictWriter(file,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def qratio(y,x,t,e,tau,v):
    # The observed combination y=(1-f0)v1+f0*v2 changes linearly with
    # f-f0. Use a flat f from 0.30 to 0.60. Independent errors are those
    # of the combination at f0, plus a floor. Treat x as measured, similar
    # to profiling the unknown true separation of the lines at each epoch.
    one=np.ones_like(t)
    W=np.diag(e**-2)
    if tau:
        g=(t>60500).astype(float)
        assert 0<g.sum()<len(g)
        W-=np.outer(W@g,W@g)/(g@W@g+tau**-2)
    W-=np.outer(W@one,W@one)/(one@W@one)
    assert np.max(abs(W@one))<1.e-10
    u=W@x;s2=1./(u@x)
    Q=W-s2*np.outer(u,u)
    assert max(abs(Q@x))<1.e-10
    def ll(z):
        # Profile mass fraction and integrate its conditional Gaussian with finite limits.
        center=.473-(z@u)*s2
        a=(.30-center)/np.sqrt(s2);b=(.60-center)/np.sqrt(s2)
        m=log_ndtr(np.where(a>0.,-a,b));l=log_ndtr(np.where(a>0.,-b,a))
        return -.5*((z@Q)*z).sum(-1)+m+np.log(-np.expm1(l-m))
    baseline=ll(y);gain=ll(y-v)-baseline
    assert abs(ll(y+63.)-baseline)<2.e-8
    # Compare analytical integration with explicit quadrature on a small subset.
    z=y-v[:8];l,w=np.polynomial.legendre.leggauss(128)
    def integrate(t):
        b=np.atleast_2d(t)[:,None,:]+(.45+.15*l[:,None]-.473)*x
        return logsumexp(-.5*((b@W)*b).sum(-1)+np.log(w),axis=1)
    tolerance=np.max(abs(gain[:8]-(integrate(z)-integrate(y))))
    assert tolerance<1.e-6,tolerance
    return gain,.473-(u@y)*s2,np.sqrt(s2),tolerance
def simulation(t,seed,power):
    u=qmc.Sobol(3,seed=seed,scramble=True).random_base2(power)
    p=65.*(1000./65.)**u[:,0]
    m=7.1*u[:,1];phase=2.*np.pi*u[:,2]
    axis=np.cbrt((71./1047.348644)*(p/365.25)**2)
    K=2.*np.pi*axis*149597870.7*m/(86400.*p*71.)
    v=K[:,None]*np.sin(2.*np.pi/p[:,None]*(t-t[0])+phase[:,None])
    return p,m,v
def run(task,power=16):
    i=[0,1,42,45,48,51,54,57,11,13,2,22,16,17,3,23][task//2];rep=task%2
    a=read(i)
    y=a['common'];x=a['drel'];t=a['mjd']
    q,m,V=simulation(t,900322+rep,power)
    out=[]
    for floor in [.20,.35,.50]:
        e=np.hypot(a['err'],floor)
        for j,tau in [(7,0.),(9,0.),(9,.30),(9,30.)]:
            L,f,ef,err=qratio(y[:j],x[:j],t[:j],e[:j],tau,V[:,:j])
            w=np.exp(L-logsumexp(L));bf=logsumexp(L)-np.log(len(L))
            order=np.argsort(m);k=np.argmax(w[order].cumsum()>=.5)
            qq=dict(design=i,rep=rep,series=a['label'],n=j,extra=floor,season=tau,f0=f,ef=ef,
                    lnBF=bf,ess=1./sum(w*w),m50=m[order[k]],p65_120=w@(q<120),p120_240=w@((q<240)&(q>=120)),
                    p240_500=w@((q>=240)&(q<500)),p500_1000=w@(q>=500),quad_diff=err)
            out.append(qq)
    save('sensitivity_%02d'%task,out)
    print(i,rep,[(r['n'],r['season'],round(r['lnBF'],3)) for r in out if r['extra']==.35],flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
