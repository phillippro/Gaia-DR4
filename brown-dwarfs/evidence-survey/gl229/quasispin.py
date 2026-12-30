"""Stellar LBL FWHM alone, independent levels and fluctuation amplitudes
per era with a shared smooth rotation kernel and a longer magnetic term.
Model averaging over additional noise is performed here on the widths only.
"""
from stellar_data import D,read,save
from scipy.special import logsumexp
from scipy.linalg import cholesky,solve_triangular
import numpy as np,sys,dynesty
data=[]
for inst in ('LBLpre','LBLpost'):
    t,y,e=np.array([[float(k[q]) for q in ['t','FWHM','sFWHM']] for k in read(D/'stellar_bins.csv') if k['inst']==inst]).T
    data.append((np.abs(t[:,None]-t),np.c_[np.ones_like(y),y-y.mean()],e**2))
def score(x,control):
    if control=='none':x=np.r_[100.,30.,1.,x]
    p,T,B,long=x[:4];q=0.
    for j,(d,y,err) in enumerate(data):
        a,b,w=x[4+3*j:7+3*j]
        u=d*(3.**.5/long)
        H=b*b*(1.+u)*np.exp(-u)
        if control!='none':
            v=2./B**2*np.sin(np.pi/p*d)**2 if control!='smooth' else 0.
            H+=a*a*np.exp(-.5*(d/T)**2-v)
        H.flat[::len(y)+1]+=err+w*w
        L=cholesky(H,lower=True,check_finite=False)
        U=solve_triangular(L,y,lower=True,check_finite=False)
        g=U.T@U
        q-=.5*(g[1,1]-g[0,1]**2/g[0,0]+np.log(g[0,0])+2.*np.log(np.diag(L)).sum())
    return q
def analyze(idx):
    rep,ix=divmod(idx,4)
    control=['wide','prior','smooth','none'][ix]
    lo,hi=np.array([[10.,6.,.25,100.]+[.25,.25,.1]*2,[180.,500.,4.,6000.]+[35.,80.,25.]*2])
    if control=='prior':lo[0]=24.;hi[0]=35.
    if control=='none':lo=lo[3:];hi=hi[3:]
    def trans(u):return lo*np.exp(np.log(hi/lo)*u)
    sampler=dynesty.NestedSampler(lambda x:score(x,control),trans,ndim=len(lo),nlive=530 if rep else 420,
                   sample='rslice' if rep else 'rwalk',walks=40,bound='multi',bootstrap=0,
                   rstate=np.random.default_rng(55067+idx))
    sampler.run_nested(dlogz=.085,print_progress=False)
    r=sampler.results
    w=np.exp(r.logwt-logsumexp(r.logwt))
    keys=['P','tau','scale','long','a1','b1','n1','a2','b2','n2'][-len(lo):]
    info=dict(model=control,rep=rep,z=r.logz[-1],sz=r.logzerr[-1],ess=1./(w@w),ncall=r.ncall.sum())
    for j,name in enumerate(keys):
        if name in ('P','scale') and control=='smooth':continue
        if name in ('a1','a2') and control=='none':continue
        v=r.samples[:,j];ix=np.argsort(v)
        for lab,x in zip(('05','16','50','84','95'),np.interp([.05,.16,.5,.84,.95],np.cumsum(w[ix])-.5*w[ix],v[ix])):
            info[name+lab]=x
        info[name+'_map']=v[r.logl.argmax()]
        if name=='P':
            for a,b in [(24,35),(27,31),(42,60),(100,140)]:
                info['frac%d_%d'%(a,b)]=w[(v>a)&(v<b)].sum()
    base='quasi%02d'%idx
    save(base,[info])
    j=np.searchsorted(np.cumsum(w),(np.arange(4096)+.5)/4096.)
    np.savez_compressed(D/(base+'.npz'),x=r.samples[j],keys=np.array(keys))
    print(info,flush=True)
if __name__=='__main__':analyze(int(sys.argv[1]))
