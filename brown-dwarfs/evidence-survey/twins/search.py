"""Nested joint fits and direct two-way comparisons on the same unit cube."""
from likelihood import *
import sys,time
from scipy.special import expit
from scipy.optimize import brentq
ROOT=P.parent/'outputs'/'twins'
CASES='base strict all median noRV gaia hst alt blue graph half long short quoted nominal alias Apeak Bpeak extended double exstrict exall exmedian replay exalias exnoRV exshort exwide solo mix proposal robust exsolo exmix exred exblue bluefull bluestamps colour colweak colstrong colflc'.split()
def root(c,j,r):return ROOT/('%s_%d_%d.npz'%(c,j,r))
def name(c,j,r):return P/('fit_%s_%d_%d.csv'%(c,j,r))
def edgefile(c,r):return P/('bridge_%s_%d.csv'%(c,r))
def identity(x):return x
def quantile(y,w):
    k=np.argsort(y)
    return np.interp([.05,.16,.5,.84,.95],np.cumsum(w[k])-.5*w[k],y[k])
def one(c,j,r,live=710):
    import dynesty
    h=Likelihood(c,j);ROOT.mkdir(exist_ok=True,parents=True)
    first=time.time()
    seed=765830+CASES.index(c)*1000+r*10+j
    def evaluate(u):
        a=h(u)
        return a if a>-1.e80 else -np.inf
    def status(z,n,num,**kw):
        if n%1250==0:print(c,j,r,n,num,z.loglstar,z.logz,z.delta_logz,time.time()-first,flush=True)
    extra={'sample':'rslice','slices':7} if r%3==1 else {'sample':'rwalk','walks':66+8*(r%3)}
    print(c,j,r,seed,live,extra,dynesty.__version__,h.dim,flush=True)
    ns=dynesty.NestedSampler(evaluate,identity,h.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**extra)
    ns.run_nested(dlogz=.065,print_func=status,print_progress=True)
    out=ns.results
    lp=out.logwt-logsumexp(out.logwt);mask=lp>-65.
    z=out.samples[mask];ll=out.logl[mask];w=np.exp(lp[mask]);w/=w.sum()
    vals=[]
    for i,u in enumerate(z):
        L,p,d=h.get(u)
        assert abs(ll[i]-L)<1.e-7
        vals.append(np.r_[p,d])
    data=np.array(vals);p=data[:,:36];m=data[:,36:]
    mx=ll.max()
    np.savez_compressed(root(c,j,r),U=z,ll=ll,w=w,p=p,meta=m,logz=out.logz[-1],seed=seed)
    x=dict(case=c,j=j,rep=r,seed=seed,algorithm=extra['sample'],n_live=live,dim=h.dim,ncall=sum(out.ncall),n=len(z),
           n_A=sum(h.data[:h.ng,7]==0),n_B=sum(h.data[:h.ng,7]>0),images=h.ni//2,nrv=len(h.rv),seconds=time.time()-first,
           logz=out.logz[-1],error=out.logzerr[-1],max_ll=mx,ess=1./(w@w))
    # Summarise marginal distributions conditional on each individual model.
    cols=dict(Pwide=p[:,0],ewide=p[:,1],q=p[:,3],sA=p[:,4],sB=p[:,5],
              pi=m[:,27],wide_mas=m[:,2],MA=m[:,4],MB=m[:,5],chi=m[:,0],rv_score=m[:,9])
    for k in h.planets:
        ii=14+7*k;s='AB'[k];period=p[:,ii];amp=p[:,ii+3];mass=m[:,6+k]
        speed=T*KV*amp/m[:,27]/period*np.sqrt((1.-p[:,ii+4]**2)/(1.-p[:,ii+1]**2))
        cols.update({'P'+s:period,'m'+s:mass,'a'+s:amp,'K'+s:speed,'e'+s:p[:,ii+1],'frac'+s:mass/m[:,4+k]})
        for v,a,b in [('p28',27.,30.),('p46',43.,49.),('p214',200.,230.),('p16',15.5,16.5)]:
            x[s+'_'+v]=w@((period>=a)&(period<=b))
        x[s+'_above1']=w@(mass>=1.)
        x[s+'_above5']=w@(mass>=5.)
    cols.update(sky=m[:,1]+m[:,36],change=m[:,36],node=np.exp(m[:,32]-np.logaddexp(m[:,32],m[:,33])),muE=m[:,23],muN=m[:,24])
    for col,y in cols.items():
        for suffix,u in zip(['05','16','50','84','95'],quantile(y,w)):x[col+suffix]=u
    print(c,j,r,x['logz'],x['error'],x['ess'],x['seconds'],flush=True)
    write(name(c,j,r),[x])
def add_block(x,u,k):
    return np.column_stack([x[:,:k],u,x[:,k:]])
def logvalues(a,U):
    return np.fromiter((a(z) for z in U),np.float64,count=len(U))
def bar(v,u):
    r=brentq(lambda x:expit(v-x).mean()-expit(x-u).mean(),-100.,100.,xtol=1.e-10)
    return r,2*expit(v-r).mean()
def bridge(c,r,n=8192):
    from scipy.stats import qmc
    seed=773230+CASES.index(c)*100+r
    rng=np.random.default_rng(seed)
    def take(j):
        with np.load(root(c,j,r)) as f:
            inds=rng.choice(len(f['w']),n,p=f['w'])
            return f['U'][inds],f['ll'][inds],float(f['logz'])
    rows=[]
    for j,k,host in [(0,2,1),(1,3,1),(0,1,0),(2,3,0)]:
        a,b=Likelihood(c,j),Likelihood(c,k)
        x,y,z=take(j);p,q,w=take(k)
        col=a.dim if host else a.dim-7*len(a.planets)
        u=qmc.Sobol(7,scramble=True,seed=seed+j*5+k).random_base2(int(np.log2(n)))
        v=logvalues(b,add_block(x,u,col))-y
        d=q-logvalues(a,np.column_stack([p[:,:col],p[:,col+7:]]))
        full,span=bar(v,d)
        aa=bar(v[:n//2],d[:n//2])[0];bb=bar(v[n//2:],d[n//2:])[0]
        rows.append(dict(case=c,rep=r,small=j,large=k,n=n,nested=w-z,bridge=full,overlap=span,half=abs(aa-bb),diff=w-z-full))
    write(edgefile(c,r),rows);print(rows,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='bridge':
        i=int(sys.argv[3]);a=sys.argv[2].split(',')
        bridge(a[i%len(a)],i//len(a)+int(sys.argv[4]))
    else:
        i=int(sys.argv[2]);a=sys.argv[1].split(',')
        one(a[(i//4)%len(a)],i%4,i//(4*len(a))+int(sys.argv[4]),int(sys.argv[3]))
