"""Absolute Newtonian mass and period tests inside a selected rectangular prior.

Do not restrict a sparse posterior. Generate new 7-dimensional coordinates.
Use either the exact prior or a normalized mixture with defensive prior mass.
The importance proposal, including its full mixture density, is held fixed
before evaluating the interacting likelihood. It gives no posterior odds.
"""
from from_null import *
from targets import spec,natural
from pathlib import Path
def unwrap(key,j,t):
    case,low,high,mode,l,u=spec[key]
    assert mode=='mass';natural(key)
    p=low*(high/low)**t[0];mass=l*(u/l)**t[3]
    return np.array([p,.6*t[1],t[2],0.,2.*t[4]-1.,T*t[5],T*t[6]]),mass
def narrow(key,j,k):
    case,low,high,mode,l,u=spec[key]
    f=O/'targets'/f'indi_{key}_{k}_{j}.npz'
    with np.load(f,allow_pickle=False) as data:
        idx=13+7*(j-1)
        t=data['p'][:,idx:idx+7].copy()
        m=data['m'][:,5+j].copy();w=data['w'].copy()
    t[:,0]=np.log(t[:,0]/low)/np.log(high/low)
    t[:,1]/=.60;t[:,3]=np.log(m/l)/np.log(u/l)
    t[:,4]=.5*(1.+t[:,4]);t[:,5:]/=T
    assert np.min(t)>-1.e-10 and np.max(t)<1.+1.e-10
    assert abs(w.sum()-1.)<1.e-10
    return t,w
class Proposal:
    cyclic=np.array([False,False,True,False,False,True,True])
    def __init__(self,key,j,method):
        self.p0=1. if method=='prior' else .30
        if self.p0==1.:return
        seed0=seed('mixture_'+key+'_'+str(j))
        C=[]
        # Proposal clouds only, never likelihood inputs. Hold fixed even
        # when adding two new independent binary fits to an ablation.
        for k in range(4 if spec[key][0]=='full' else 2):
            a,w=narrow(key,j,k)
            # Fixed equal-weight approximation, used only as proposal.
            r=np.random.default_rng(seed0+37*k)
            c=np.cumsum(w);c[-1]=1.
            C.append(a[np.searchsorted(c,(np.arange(768)+r.random(768))/768.)])
        self.C=np.vstack(C);self.N=len(self.C)
        h=np.array([.060,.17,.14,.240,.130,.095,.135])
        self.left=np.where(self.cyclic,self.C-h,np.maximum(self.C-h,0.))
        r=np.where(self.cyclic,self.C+h,np.minimum(self.C+h,1.))
        self.width=r-self.left
        self.density=1./self.width.prod(1)
        assert np.max(self.width)<1. and self.width.min()>0.
    def sample(self,q):
        t=q[:7].copy()
        if self.p0==1.:return t,0.
        ix=int(q[8]*self.N)
        if q[7]>self.p0:t=(self.left[ix]+t*self.width[ix])%1.
        inside=np.all(((t-self.left)%1.)<self.width,axis=1)
        assert q[7]<=self.p0 or inside[ix]
        g=self.p0+(1.-self.p0)*self.density[inside].sum()/self.N
        return t,-np.log(g)
def run(i,key,ng,n,years,tag,method,verify):
    tic=time.time();case,low,high,law,l,u=spec[key]
    assert case in ('full','gaia') and law=='mass'
    h=Setup(case);quad=grid(h.d,3)
    a,block=divmod(i,ng);rep,k=divmod(a,2);j=k+1
    f,b=readfit(case,rep,0)
    assert b['observations']==digest(h.d)
    cdf=np.cumsum(b['w']);cdf[-1]=1.
    prior=Proposal(key,j,method)
    ss=seed(f'mass_arc_{tag}_{key}_{rep}_{j}')
    rng=qmc.Sobol(10,scramble=True,seed=ss)
    if block:rng.fast_forward(block*n)
    data=rng.random(n);output=[]
    for r,t in enumerate(data):
        idx=np.searchsorted(cdf,t[0]);x=b['p'][idx].copy();m=b['meta'][idx]
        off=13+7*(j-1)
        draws,correction=prior.sample(t[1:])
        xi,mass=unwrap(key,j,draws)
        x[off:off+7]=xi
        anchor=mass/[67.,53.][j-1]
        fields=dict(tag=tag,cell=key,case=case,model=j,years=years,rep=rep,block=block,ng=ng,n=n,
                i=r,index=idx,P=xi[0],trial=mass,e=xi[1],ci=xi[4],phase=xi[2],node=xi[5],peri=xi[6],
                proposal=method,correction=correction,seed=ss)
        for physical in [False,True]:
            a=one(h,j,x,m,anchor,quad,physical,years,verify,'free',mass=mass)
            if 'logw' in a:
                assert abs(a['mass']-mass)<1.e-10
                a['bare']=a['logw'];a['logw']+=correction
                step=jump(h,j,x,anchor,quad,physical) if verify else None
                if verify:
                    z,_=project(h,j,x,step,anchor,quad,physical)
                    q=mass/h.many(z[None],0)[1][0,j+3]
                    assert abs(a['actual_frac']-q)<1.e-11
                a['frac']=a.pop('actual_frac')
            output.append(dict(fields,law='dynamical' if physical else 'ellipse',**a))
        if verify or (r+1)%64==0:print(ss,r,a['out'],a.get('logw'),a.get('err'),time.time()-tic,flush=True)
    assert len(output)==2*n
    save(f'arc/{tag}_{key}_{j}_{rep}_{block}',output)
def survival(i,key,ng,n,years,tag):
    # Independent prior integrations at the same physical masses.
    case,low,high,law,l,u=spec[key];assert law=='mass';natural(key)
    a,block=divmod(i,ng);rep,j=divmod(a,2);j+=1
    rng=qmc.Sobol(14,scramble=True,seed=seed(f'prior_arc_{tag}_{key}_{j}_{rep}'))
    if block:rng.fast_forward(block*n)
    rows=[]
    for j0,t in enumerate(rng.random(n)):
        P,e,phi,lq=lo+(hi-lo)*t[:4];P=np.exp(P)*Y
        mt=J*.075*(.16/.075)**t[4];q=np.exp(lq)
        ma,mb=mt/(1.+q),mt*q/(1.+q)
        x,mass=unwrap(key,j,t[7:])
        a=dict(P=P,ebin=e,mean=phi,c=2*t[5]-1.,node0=0.,peri=t[6]*T,ma=ma,mb=mb,
               p=x[0],e=x[1],phase=x[2],frac=mass/[ma,mb][j-1],ci=x[4],node=x[5],omega=x[6])
        assert .001<a['frac']<1./11.
        # A common rotation of all nodes leaves every retention criterion unchanged.
        result=test(*setup(a,j),years)
        rows.append(dict(tag=tag,case=case,cell=key,model=j,years=years,rep=rep,block=block,ng=ng,n=n,
                         i=j0,mass=mass,p=x[0],**result))
    save(f'arcprior/{tag}_{key}_{j}_{rep}_{block}',rows)
if __name__=='__main__':
    _,ix,kind,key,ng,n,y,tag,method=sys.argv
    if kind=='prior':survival(int(ix),key,int(ng),int(n),int(y),tag)
    else:
        assert kind in ('test','run') and method in ('box','prior')
        run(int(ix),key,int(ng),int(n),int(y),tag,method,kind=='test')

