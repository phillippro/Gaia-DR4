"""Paired A/B searches and bidirectional checks on normalized prior space."""
from likelihood import *
import sys,time,zlib
from scipy.special import expit
from scipy.optimize import brentq
from scipy.stats import qmc
ROOT=P.parent/'outputs'/'duals'
S=P/'results'
def stamp(c,j,r):return '%s_%d_%d'%(c,j,r)
def root(c,j,r):return ROOT/(stamp(c,j,r)+'.npz')
def name(c,j,r):return S/('fit_'+stamp(c,j,r)+'.csv')
def edgefile(c,r):return S/('bridge_%s_%d.csv'%(c,r))
def identity(x):return x
def quantile(y,w):
    k=np.argsort(y)
    return np.interp([.05,.16,.5,.84,.95],np.cumsum(w[k])-.5*w[k],y[k])
def seed(c,j,r,base=0):
    return (zlib.crc32(c.encode('ascii'))+67*r+521*j+base)%2**32
def one(c,j,r,live=520):
    import dynesty
    h=Likelihood(c,j);ROOT.mkdir(exist_ok=True,parents=True);S.mkdir(exist_ok=True)
    first=time.time()
    key=seed(c,j,r)
    def evaluate(u):
        a=h(u)
        return a if a>-1.e80 else -np.inf
    def status(z,n,num,**kw):
        if n%1200==0:print(c,j,r,n,num,z.loglstar,z.logz,z.delta_logz,time.time()-first,flush=True)
    extra={'sample':'rslice','slices':6} if r%3==1 else {'sample':'rwalk','walks':56+6*(r%3)}
    print(c,j,r,key,live,extra,dynesty.__version__,h.dim,flush=True)
    ns=dynesty.NestedSampler(evaluate,identity,h.dim,nlive=live,bound='multi',rstate=np.random.default_rng(key),**extra)
    ns.run_nested(dlogz=.07,print_func=status,print_progress=True)
    out=ns.results
    lp=out.logwt-logsumexp(out.logwt);mask=lp>-64.
    z=out.samples[mask];ll=out.logl[mask];w=np.exp(lp[mask]);w/=w.sum()
    p=np.empty((len(z),len(h.u)));m=np.empty((len(z),len(h.o)))
    for i,u in enumerate(z):
        L,p[i],m[i]=h.get(u)
        assert abs(ll[i]-L)<1.e-7
    np.savez_compressed(root(c,j,r),U=z,ll=ll,w=w,p=p,meta=m,logz=out.logz[-1],seed=key)
    x=dict(case=c,j=j,rep=r,seed=key,algorithm=extra['sample'],n_live=live,dim=h.dim,ncall=sum(out.ncall),n=len(z),
           n_A=sum(h.data[:h.ng,7]==0),n_B=sum(h.data[:h.ng,7]>0),paired=int(h.data[:,9].sum()),images=h.ni//2,nrv=len(h.rv),
           seconds=time.time()-first,logz=out.logz[-1],error=out.logzerr[-1],max_ll=ll.max(),ess=1./(w@w),K=h.K)
    cols=dict(sA=p[:,4],sB=p[:,5],pi=m[:,36],MA=m[:,4],MB=m[:,5],chi=m[:,0],rv_score=m[:,9],
              sky=m[:,1]+m[:,49],change=m[:,49],muE=m[:,32],muN=m[:,33])
    if h.close:
        cols.update(Pwide=p[:,0],ewide=p[:,1],q=p[:,3],wide_mas=m[:,2],ci=m[:,3])
        x['mass_limit']=w@(m[:,5]>80.)
        x['face']=w@(abs(m[:,3])>.993)
        x['Pedge']=w@((p[:,0]<h.prange[0]*1.1)|(p[:,0]>h.prange[1]/1.1))
    if h.src:cols.update(rvJ=p[:,49])
    for k in h.planets:
        ii=14+7*k;s='AB'[k];period=p[:,ii];amp=p[:,ii+3];mass=m[:,6+k]
        length=amp/m[:,36] if h.close else amp
        alpha=amp if h.close else amp*m[:,36]
        speed=T*KV*length/period*np.sqrt((1.-p[:,ii+4]**2)/(1.-p[:,ii+1]**2))
        cols.update({'P'+s:period,'m'+s:mass,'a'+s:alpha,'K'+s:speed,'e'+s:p[:,ii+1],'frac'+s:m[:,50+k]})
        for v,a,b in [('short',10.,30.),('mid',30.,100.),('long',100.,300.),('p256',250.,264.)]:
            x[s+'_'+v]=w@((period>=a)&(period<b))
        x[s+'_above1']=w@(mass>=1.)
        x[s+'_above5']=w@(mass>=5.)
        x[s+'_above03']=w@(m[:,50+k]>=.03)
    for col,y in cols.items():
        for suffix,u in zip(['05','16','50','84','95'],quantile(y,w)):x[col+suffix]=u
    print(c,j,r,x['logz'],x['error'],x['ess'],x['seconds'],flush=True)
    if hasattr(h,'summarize'):h.summarize(x,p,m,w,quantile)
    write(name(c,j,r),[x])
def add_block(x,u,k):
    return np.column_stack([x[:,:k],u,x[:,k:]])
def logvalues(a,U):
    return np.fromiter((a(z) for z in U),np.float64,count=len(U))
def bar(v,u):
    f=lambda x:expit(v-x).mean()-expit(x-u).mean()
    if f(-400.)<=0. or f(400.)>=0.:return np.nan,0.
    r=brentq(f,-400.,400.,xtol=1.e-9)
    return r,2*expit(v-r).mean()
def bridge(c,r,n=8192):
    key=seed(c,0,r,10000197);rng=np.random.default_rng(key)
    def take(j):
        with np.load(root(c,j,r)) as f:
            inds=rng.choice(len(f['w']),n,p=f['w'])
            return f['U'][inds],f['ll'][inds],float(f['logz'])
    rows=[];mem=[take(j) for j in range(4)]
    for j,k,host in [(0,2,1),(1,3,1),(0,1,0),(2,3,0)]:
        a,b=Likelihood(c,j),Likelihood(c,k)
        x,y,z=mem[j];p,q,w=mem[k]
        col=a.dim if host else a.dim-7*len(a.planets)
        u=qmc.Sobol(7,scramble=True,seed=key+j*5+k).random_base2(int(np.log2(n)))
        v=logvalues(b,add_block(x,u,col))-y
        d=q-logvalues(a,np.column_stack([p[:,:col],p[:,col+7:]]))
        full,span=bar(v,d)
        aa=bar(v[:n//2],d[:n//2])[0];bb=bar(v[n//2:],d[n//2:])[0]
        rows.append(dict(case=c,rep=r,small=j,large=k,n=n,nested=w-z,bridge=full,overlap=span,half=abs(aa-bb),diff=w-z-full))
    write(edgefile(c,r),rows);print(rows,flush=True)
def main():
    if sys.argv[1]=='bridge':
        i=int(sys.argv[3]);a=sys.argv[2].split(',')
        bridge(a[i%len(a)],i//len(a)+int(sys.argv[4]),int(sys.argv[5]))
    else:
        i=int(sys.argv[2]);a=sys.argv[1].split(',')
        one(a[(i//4)%len(a)],i%4,i//(4*len(a))+int(sys.argv[4]),int(sys.argv[3]))
if __name__=='__main__':main()
