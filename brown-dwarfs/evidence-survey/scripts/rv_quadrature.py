"""Integrate the stellar velocity noise independently of posterior jitter draws.

Eliminate the constant zero point for each instrument in the orthogonal
contrast space. At fixed red fraction the two covariance components can
be diagonalized once, simultaneously for every value of log jitter.
All integrals use normalized independent priors. The red fraction is
shared, so integrate it *after* multiplying instrument likelihoods.
"""
from pathlib import Path
from numpy.polynomial.legendre import leggauss
import numpy as np, csv
from scipy.special import logsumexp
from scipy.linalg import solve_triangular
D=Path(__file__).resolve().parents[1]
def grid(k):
    x,w=leggauss(k)
    return (x+1.)/2.,np.log(w/2.)

def nuisance(d,hd):
    if hd!='72946':return {}
    t=d['tr'];k=np.flatnonzero(d['ins'][d['ii']]=='SOPHIE')
    with (D/'inputs/activity72946.csv').open() as f:
        rows={int(r['index']):r for r in csv.DictReader(f) if r['inst']=='SOPHIE'}
    # A deletion can shift the row number of every later SOPHIE
    # measurement. Match by time and check the full version by index.
    ix=[]
    for day in t[k]:
        i,=[n for n,u in rows.items() if abs(float(u['t'])-day)<1.e-7]
        ix.append(i)
    assert len(set(ix))==len(ix) and len(ix) in (len(rows),len(rows)-1)
    if len(ix)==len(rows):np.testing.assert_array_equal(ix,k)
    bis=np.array([float(rows[i]['BIS']) for i in ix])
    # Stress tests only. The published measurements already include
    # instrumental corrections. No value of either coefficient is fitted
    # from the residuals and then reused as prior information.
    b=(bis-bis.mean())*.50;f=(t[k]<55729.5)*6.
    return {'SOPHIE':{'step':f[:,None],'bis':b[:,None],'both':np.c_[b,f]}}

class Contrast:
    def __init__(self,t,err,jscale,reds,js,lj,cols=None):
        n=len(t)
        assert n>=1 and err.min()>0. and jscale>0.
        R=np.linalg.qr(np.ones((n,1)),mode='complete')[0][:,1:]
        C=np.diag(err**2)
        if cols is not None:C+=cols@cols.T
        chol=np.linalg.cholesky(R.T@C@R)
        X=solve_triangular(chol,R.T,lower=True).T
        logdet=2.*np.log(chol.diagonal()).sum()+np.log(n)
        U=np.exp(-abs(t[:,None]-t[None,:])/10.)
        A=X.T@X;B=X.T@U@X
        vals,W=np.linalg.eigh((1.-reds[:,None,None])*A+reds[:,None,None]*B)
        assert np.all(vals>=-1.e-8)
        self.X=(X@W).transpose(1,0,2).reshape(n,-1).copy()
        V=1.+vals[:,:,None]*(js*jscale)**2
        self.slope=np.ascontiguousarray(-.5/V)
        self.intercept=lj-.5*(np.log(V).sum(1)+logdet)
        self.n=n;self.nr=len(reds)
    def value(self,Y):
        U=Y@self.X
        g=(U.reshape(len(Y),self.nr,self.n-1)**2).transpose(1,0,2)
        v=(g@self.slope)+self.intercept[:,None,:]
        return logsumexp(v,axis=2).T
def contrast_dense(y,T,e,jit,red,z=None):
    C=jit**2*red*np.exp(-np.abs(T[:,None]-T)/10.)
    C.flat[::len(C)+1]+=e**2+jit**2*(1.-red)
    if z is not None:C+=z@z.T
    L=np.linalg.cholesky(C)
    a=solve_triangular(L,np.c_[np.ones(len(T)),y-y.mean()],lower=True)
    u,d=a.T
    l=u@u
    return -.5*((d@d)-(u@d)**2/l+np.log(l))-np.log(L.diagonal()).sum()
class Noise:
    def __init__(self,d,hd,nr=12,nj=32,custom=True,red=None,jitter=None):
        r,self.lw=grid(nr);self.red=.9*r
        if red is not None:
            assert 0<=red<=.9 and nr==1
            self.red[0]=red
        u,lj=grid(nj)
        self.j=np.exp(np.log(4.)*(2.*u-1.))
        self.d=d;self.models=[]
        self.corr=nuisance(d,hd) if custom else {}
        self.labels=['nominal']+sorted({k for v in self.corr.values() for k in v})
        self.nr=nr;self.nj=nj
        for i,name in enumerate(d['ins']):
            k=np.flatnonzero(d['ii']==i)
            t=d['tr'][k];err=d['er'][k];scale=d['jprior'][i]
            if jitter is not None:
                scale=jitter[i]
                assert nj==1
            offered=dict(nominal=None,**self.corr.get(name,{}))
            if 'act' in d:
                # In the seasonal fit the annual sinusoids and scaled
                # activity indices have independent unit Gaussian priors.
                assert not d['features'] and 'glitch' not in d and not self.corr
                A=d['act'][k]
                nc=int(A[0,3]);assert np.all(A[:,3]==nc)
                assert np.all(A[:,1]==0.)
                np.testing.assert_allclose(A[:,0],np.exp(-np.r_[0.,np.diff(t)]/10.))
                if nc:offered['nominal']=A[:,4:4+nc]
            opts={tag:Contrast(t,err,scale,self.red,self.j,lj,cols)
                   for tag,cols in offered.items()}
            self.models.append((k,opts))
    def calc(self,Y):
        assert Y.ndim==2 and Y.shape[1]==len(self.d['tr'])
        score=np.zeros((len(Y),self.nr))
        add=np.zeros((len(self.labels),len(Y),self.nr))
        for k,ops in self.models:
            v=Y[:,k].copy(order='C');v-=v.mean(1)[:,None]
            q=ops['nominal'].value(v)
            score+=q
            for tag,u in ops.items():
                if tag!='nominal':add[self.labels.index(tag)]+=u.value(v)-q
        return logsumexp(add+score+self.lw,axis=2).T
    def dense(self,y):
        d=self.d;parts=np.empty((len(self.labels),self.nr))
        v,lj=grid(self.nj)
        for i,r in enumerate(self.red):
            for h,label in enumerate(self.labels):
                a=0.
                for j,name in enumerate(d['ins']):
                    k=self.models[j][0]
                    z=self.corr.get(name,{}).get(label)
                    if 'act' in d:z=d['act'][k,4:]
                    a+=logsumexp(lj+[contrast_dense(y[k],d['tr'][k],d['er'][k],s*d['jprior'][j],r,z) for s in self.j])
                parts[h,i]=a
        return logsumexp(parts+self.lw,axis=1)
def verify():
    rng=np.random.default_rng(7469265)
    for k in ('72946','13724','206893','4747','190406','984'):
        with np.load(D/'inputs'/(k+'.npz'),allow_pickle=False) as x:
            d={v:x[v] for v in ('tr','er','ins','ii','jprior')}
        y=rng.standard_normal((4,len(d['tr'])))*np.hypot(d['er'],d['jprior'][d['ii']])
        y+=rng.uniform(-4.e4,4.e4,(len(y),len(d['ins'])))[:,d['ii']]
        n=Noise(d,k,5,7);r=n.calc(y)
        np.testing.assert_allclose(r[1],n.dense(y[1]),atol=1.e-7,rtol=0.)
        a=Noise(d,k,14,36).calc(y)
        b=Noise(d,k,24,64).calc(y)
        print(k,len(d['tr']),n.labels,'abs',max(abs(a-b).ravel()),'relative',max(abs(np.diff(a-b,axis=0)).ravel()),flush=True)
if __name__=='__main__':verify()
