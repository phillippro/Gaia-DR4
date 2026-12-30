"""Thermal source size and crossing-time consistency tests. No odds for a population."""
from thermal import *
from prediction import parameters,quant,ess,softmax
from scipy.stats import norm

def compact_flux(R,L,b='r'):
    # Integral over a uniform-source model's finite emitting support.
    # In fact, the cap also holds for any thermal map confined to that support.
    return 1.e29*rj(b)/DA**2*(np.pi*R**2)**.75*(L/(4*SB))**.25
def min_source(F,L):
    return (F*1.e-29*DA**2/rj())**(2./3)*(4*SB/L)**(1./6)/np.sqrt(np.pi)
def disk_lum(F,R):
    return (F*1.e-29*DA**2/rj())**4*4*SB/(np.pi*R**2)**3
def bound_w(d,ev,stage,lo=0.):
    q,z,k=parameters(d)
    if stage=='joint':q=q+k*k;z=z+k*ev.Y
    l,m,s=integrate(q,z,d['cap'],np.inf,lo)
    return softmax(l+d['offset']),m,s
def prob_leq(m,s,cap,x):
    a=-m/s
    return np.where(x<=0,0.,np.where(x>=cap,1.,
         np.exp(np.minimum(0,logrange(a,(np.maximum(0.,x)-m)/s)-logrange(a,(cap-m)/s)))))
def feasible(d,ev,name):
    """Conditional posterior fractions under the phenomenological fit.
    A candidate passing one inequality can still fail the remaining physics.
    """
    records=[];dists=[]
    for stage in ['train','joint']:
        w,m,s=bound_w(d,ev,stage)
        cap=d['cap']
        nr=32
        from prediction import quadrature
        u,ww=quadrature(nr)
        A=draws(m[:,None],s[:,None],cap[:,None],u[None,:])
        w2=(w[:,None]*ww).ravel()
        for L in [3.e45,1.e47,1.e48]:
            minr=min_source(A*U,L)
            if 'rho' in d:
                speed=(minr*(1+Z)/(d['rho']*d['tE'])[:,None])/86400.e5
                lo,med,hi=quant(speed.ravel(),w2,[.05,.5,.95])
                x=dict(name=name,stage=stage,L=L,v_05=lo,v_50=med,v_95=hi)
                dists.append(x)
            else:
                speed=None
            for v in [300.,1000.,2000.]:
                RE=d['tE']*v*86400.e5/(1+Z)
                if 'rho' in d:
                    limit=compact_flux(RE*d['rho'],L)/U
                    frac=prob_leq(m,s,cap,limit)
                else:
                    # Single-point lens with no imposed source radius.
                    # This is a kinematic diagnostic using the observed contrast,
                    # not a likelihood. The contrast and inference use the same data.
                    limit=maxF(L,(RE/radius(1.,1.))**2)
                    delta=float(rows('contrasts.csv',RES)[0]['delta'])
                    frac=(limit>=delta).astype(float)
                f=w@frac
                vals=[np.average(frac[d['block']==j],weights=w[d['block']==j]) for j in np.unique(d['block'])]
                if f>0:
                    ef=ess(w*frac/f)
                else:ef=0.
                records.append(dict(name=name,stage=stage,L=L,v=v,prob=f,eff=ef,lower=min(vals),upper=max(vals),
                         n_above_half=int((frac>.5).sum()),ESS=ess(w)))
    return records,dists

def reported():
    # Direct check of reported uniform-source radii, including the long binary.
    out=[]
    for name,mass,rho in [('table_finite',.12,.03),('table_binary',26.6,.00026)]:
        a=np.load(ROOT/'tmp'/('stats_'+name+'.npz'))
        d=dict(a)
        for stage in ['train','joint']:
            w,m,s=bound_w(d,Event(),stage)
            from prediction import quadrature
            u,ww=quadrature(128)
            a=draws(m[:,None],s[:,None],d['cap'][:,None],u[None,:])
            f=quant((a*U).ravel(),(w[:,None]*ww).ravel(),[.05,.50,.95])
            R=rho*radius(mass,20.)
            out.append(dict(name=name,stage=stage,M=mass,rho=rho,R=R,flux05=f[0],flux50=f[1],flux95=f[2],
                minL05=disk_lum(f[0],R),minL50=disk_lum(f[1],R),maxFlux1e48=compact_flux(R,1.e48)))
    write('reported_disks.csv',out)
if __name__=='__main__':
    reported()
