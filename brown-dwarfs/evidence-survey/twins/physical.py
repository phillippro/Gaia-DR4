"""Translation between the two independent Luhman 16 integrands.

The direct calculation uses flat coordinates for all 11 sky coefficients.
No conditional normal deviations are sampled. The mass fraction itself,
on a normalized log interval, is sampled in each inner orbit. A common
physical state can be evaluated with and without a specified inner orbit.
"""
from likelihood import *
from pathlib import Path
import search
import sys
from scipy.stats import qmc
S=P/'smc'
A=17;B=24
class Direct:
    def __init__(self,case,parent,add,region='all',lo=.001,hi=.1):
        assert (parent,add) in ((0,1),(0,2),(1,2),(2,1))
        self.parent=parent;self.add=add;self.side='AB'[add==2]
        self.c=case;self.h=Likelihood(case,parent)
        assert self.h.law==2 and self.h.period==(10.,300.)
        assert region in ('in','out','all')
        self.region=region;self.pos=B if add==2 else A
        self.fixed=A+B-self.pos
        self.lo,self.hi=lo,hi
        self.t1=np.log(93./10.)/np.log(30.);self.t2=np.log(102./10.)/np.log(30.)
        self.prior={'in':self.t2-self.t1,'out':1.-self.t2+self.t1,'all':1.}[region]
        self.volume=self.prior*np.log(hi/lo)/np.log(100.)
        lib=ct.CDLL(str(P.parent/'lib'/'lu_smc.so'))
        self.fn=lib.lu_batch
        self.fn.argtypes=[ct.c_void_p]+[ct.c_int]*3+[ct.c_void_p]*2
        self.fn.restype=ct.c_int
    def physical(self,x):
        r=x.copy(order='C');i=self.pos
        r[:,0]=15.*np.power(4.,x[:,0]);r[:,1]*=.8;r[:,2]-=.5
        r[:,3]=.45*np.power(1.5/.45,x[:,3]);r[:,4:6]=.03*np.power(1000.,x[:,4:6])
        if self.region=='in':r[:,i]=self.t1+self.prior*x[:,i]
        if self.region=='out':
            f=self.prior*x[:,i];r[:,i]=np.where(f<self.t1,f,f+1.-self.prior)
        for j in (A,B):
            l,h=(self.lo,self.hi) if j==i else (.001,.10)
            r[:,j]=10.*np.power(30.,r[:,j]);r[:,j+1]*=.8
            r[:,j+3]=l*np.power(h/l,r[:,j+3])
            r[:,j+4]=2.*r[:,j+4]-1.
            r[:,j+5:j+7]*=T
        return r
    def evaluate(self,x):
        assert x.shape[1]==31 and x.dtype==np.float64
        p=self.physical(x)
        z=np.empty((len(p),19))
        r=self.fn(self.h.ptr,self.parent,self.add,len(x),p.ctypes.data,z.ctypes.data)
        assert r==0 and np.isfinite(z).all()
        return z
    @staticmethod
    def convert(u,p,m,j):
        x=np.full((len(p),31),.5);x[:,:6]=u[:,:6];x[:,6:17]=m[:,21:32]
        for k in (0,1):
            if not j&(1<<k):continue
            i=A+k*7;q=14+k*7
            x[:,i]=np.log(p[:,q]/10.)/np.log(30.)
            x[:,i+1]=p[:,q+1]/.8;x[:,i+2]=p[:,q+2]
            x[:,i+3]=np.log(m[:,6+k]/m[:,4+k]/.001)/np.log(100.)
            x[:,i+4]=(p[:,q+4]+1.)/2.
            x[:,i+5:i+7]=p[:,q+5:q+7]/T
        assert np.all((x[:,17:]>=-1.e-9)&(x[:,17:]<=1.+1.e-9))
        return x
    def start(self,rep,n,seed):
        rng=np.random.default_rng(seed)
        with np.load(search.root(self.c,self.parent,rep)) as s:
            w=s['w'];idx=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random(n))/n)
            rng.shuffle(idx)
            x=self.convert(s['U'][idx],s['p'][idx],s['meta'][idx],self.parent)
            U=qmc.Sobol(7,scramble=True,seed=seed+64918).random_base2(round(np.log2(n)))
            x[:,self.pos:self.pos+7]=U
            y=self.evaluate(x)
            e=verify(self.h,s['ll'][idx],s['p'][idx],s['meta'][idx],y,False)
            return x,y,idx,e
def verify(h,loglike,p,m,y,full):
    # Proposal Jacobian. det in the conditional calculation contains
    # (n - 11) log(2pi), the data precision factors and -log det R.
    w=np.log(h.W.diagonal()).sum()
    s=h.data[:h.ng,4]**2+h.extra[:,0]**2
    wd=w-.5*np.log(s+p[:,4+h.data[:h.ng,7].astype(int)]**2).sum(axis=1)
    g2=(p[:,6:11]**2).sum(1)+(p[:,30:36]**2).sum(1)
    jac=m[:,1]+.5*m[:,0]+.5*len(h.data)*np.log(T)-wd+.5*g2
    d=y[:,0]+(y[:,1] if full else 0.)+jac+p[:,28]-loglike
    e=np.array([abs(d).max(),abs(y[:,6+int(full)]-m[:,9]).max(),
                abs(y[:,8]+p[:,28]-m[:,8]).max(),abs(y[:,9:11]-m[:,4:6]).max()])
    assert max(e)<3.e-5,(h.which,h.model,e)
    return e
def check(cases,n,fromfile=False):
    S.mkdir(exist_ok=True)
    from check import start
    rng=np.random.default_rng(515013)
    tab=[]
    for c in cases.split(','):
        for j,k in [(0,1),(0,2),(1,2),(2,1)]:
            d=Direct(c,j,k)
            for full in [False,True]:
                model=j|k if full else j
                h=Likelihood(c,model)
                if fromfile:
                    with np.load(search.root(c,model,0)) as z:
                        use=rng.choice(len(z['w']),n,p=z['w'],replace=True)
                        ll,p,m,u=[z[f][use] for f in ('ll','p','meta','U')]
                else:
                    Z=[]
                    for i in range(400*n):
                        x=rng.uniform(.01,.99,h.dim)
                        x[:6]=start(h)[:6]+rng.normal(size=6)*[.003,.003,.0001,.001,.005,.005]
                        l,p,m=h.get(x)
                        if l>-1.e80:Z.append((l,p,m,x.copy()))
                        if len(Z)==n:break
                    assert len(Z)==n
                    ll,p,m,u=(np.asarray(z) for z in zip(*Z))
                x=d.convert(u,p,m,model)
                y=d.evaluate(x)
                e=verify(h,ll,p,m,y,full)
                assert np.max(abs(y[:,1]-((y[:,3]-y[:,2])+(y[:,5]-y[:,4])+(y[:,7]-y[:,6]))))<1.e-5
                tab.append(dict(case=c,parent=j,add=k,full=full,n=len(p),score=e[0],rv=e[1],prior=e[2],mass=e[3]))
    print('verified',len(tab)*n,'physical states',max(v['score'] for v in tab))
    write(S/('verified_'+('posterior' if fromfile else 'prior')+'.csv'),tab)
if __name__=='__main__':check(sys.argv[1],int(sys.argv[2]),len(sys.argv)>3)

