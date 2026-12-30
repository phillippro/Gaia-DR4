"""Independent SMC check for Luhman 16.

Initialize in physical coordinates on the parent model. Add one independent
orbit with a normalized mass/period prior. Anneal the ratio of the likelihood
at full wobble to that with no extra orbit, evaluated at the very same sky
parameters. This differs from the conditional-linear nested sampler. In
particular the likelihood while tempering has no moving mass-support cuts.
"""
from physical import *
from scipy.optimize import brentq
import zlib,time
OUT=P.parent/'outputs'/'luphysical'
def ancestors(idx):
    p=np.bincount(idx)/len(idx)
    return len(p[p>0]),1./(p@p),p.max()
def weights(x):
    logw=logsumexp(x);p=np.exp(x-logw)
    return p,logw-np.log(len(p)),1./(len(p)*(p@p))
def frequency(z):
    # Power of two for the median and quantile Monte Carlo checks.
    return np.quantile(z,[.05,.16,.50,.84,.95])
def draws(w,rng):
    n=len(w)
    order=rng.permutation(n)
    l=np.cumsum(w[order]);l[-1]=1.
    raw=order[np.searchsorted(l,(np.arange(n)+rng.random())/n)]
    rng.shuffle(raw)
    return raw
def mutate(d,x,y,t,rng,turns):
    # A random donor difference from the opposite half is symmetric
    # conditionally on that half. Update the halves in succession.
    # The endpoints of normalized coordinates are identified (wrap).
    n=len(x);m=n//2;assert n==2*m
    k=d.pos;v=d.fixed
    active=np.r_[np.arange(17),np.arange(k,k+7)]
    if d.parent:active=np.r_[active,np.arange(v,v+7)]
    acc=np.zeros(4);num=np.zeros(4)
    for turn in range(turns):
        for op in range(3):
            h=rng.permutation(n).reshape(2,m)
            for a,b in (h,h[::-1]):
                z=x[a].copy();mode=op
                if op==0 or (op==2 and turn%2==0):
                    cols=np.arange(17) if op==0 else active
                    left=rng.integers(m,size=m);right=(left+rng.integers(1,m,size=m))%m
                    delta=x[b[left]][:,cols]-x[b[right]][:,cols]
                    sc=rng.choice([.40,.78,1.,1.6],size=m)
                    z[:,cols]+=2.38/np.sqrt(2.*len(cols))*sc[:,None]*delta
                    z[:,cols]+=rng.normal(size=(m,len(cols)))*1.e-7
                else:
                    j=v if d.parent and op==2 else k
                    if j==v:mode=3
                    # Symmetric updates. A full prior refresh changes
                    # frequency modes. Narrow steps retain phase coherence.
                    code=rng.random(m)
                    sel=code<.20
                    z[sel,j:j+7]=rng.random((sum(sel),7))
                    ix=np.where((code>=.20)&(code<.28))[0]
                    z[ix,j+5:j+7]+=.5
                    ix=np.where((code>=.28)&(code<.48))[0]
                    col=rng.integers(j,j+7,size=len(ix));z[ix,col]=rng.random(len(ix))
                    ix=np.where(code>=.48)[0]
                    step=10.**rng.uniform(-.6,.40,len(ix))
                    z[ix,j:j+7]+=rng.normal(size=(len(ix),7))*step[:,None]*[.0018,.10,.069,.082,.088,.059,.064]
                z[:,:6]%=1.;z[:,17:]%=1.
                yy=d.evaluate(z)
                accept=(yy[:,0]-y[a,0]+t*(yy[:,1]-y[a,1]))>np.log(rng.random(m))
                x[a[accept]]=z[accept];y[a[accept]]=yy[accept]
                acc[mode]+=sum(accept);num[mode]+=m
    return np.divide(acc,num,out=np.zeros(4),where=num>0)
def run(lab,rep,n,turns,target,tag,save=True):
    case,code,region,q=lab.split(':')
    j,k=map(int,code);d=Direct(case,j,k,region,int(q)/1000.)
    seed=zlib.crc32((lab+'-'+tag).encode())+rep*139
    tic=time.time()
    rng=np.random.default_rng(seed);r=rep%2
    x,y,idx,err=d.start(r,n,seed)
    base=dict(case=case,parent=j,add=k,side=d.side,region=region,q_min=d.lo,q_max=d.hi,prior=d.volume,
              rep=rep,source_rep=r,tag=tag,N=n,turns=turns,target=target,seed=seed)
    old=time.time();path=[];t=0.;ln=0.;ans=[];parent=idx.copy()
    n0,e0,p0=ancestors(idx)
    print(lab,rep,'start',n0,e0,p0,max(err),np.median(y[:,1]),flush=True)
    while t<1.:
        s=y[:,1];a=t
        def ess(t):return weights((t-a)*s)[2]
        t=1. if ess(1.)>=target else brentq(lambda w:ess(w)-target,a,1.,xtol=1.e-12)
        w,g,e=weights((t-a)*s)
        left=s.mean();ii=draws(w,rng);ln+=g
        x=x[ii];y=y[ii];parent=parent[ii]
        m,me,mx=ancestors(parent)
        ac=mutate(d,x,y,t,rng,turns)
        right=y[:,1].mean()
        # Reverse exponential average and weighted mean from both
        # endpoints. These diagnostics need not be stable on wide steps.
        wb,back,be=weights(-(t-a)*y[:,1])
        row=dict(**base,step=len(path),start=a,end=t,increment=g,lnZ=ln,fwd_ess=e*n,fwd_max=w.max(),
                 rev_ess=be*n,rev_max=wb.max(),back=-back,reverse_gap=g+back,
                 before=left,after=right,alive=m,ancestor_ess=me,largest_family=mx,
                 move_outer=ac[0],move_inner=ac[1],move_joint=ac[2],move_other=ac[3],
                 seconds=time.time()-old)
        old=time.time();path.append(row)
        print('step',len(path),round(t,6),round(g,4),round(ln,4),round(me),round(mx,3),np.round(ac,3),round(old-tic,2),flush=True)
        assert len(path)<=128 and np.all(y[:,0]>-1.e80)
    p=d.physical(x);i=d.pos
    final=dict(**base,lnBF=ln,BF=np.exp(ln),ln_weighted=ln+np.log(d.volume),
            weighted=np.exp(ln)*d.volume,steps=len(path),seconds=time.time()-tic,
            n_initial=n0,ess_initial=e0,initial_peak=p0,alive=m,ancestor_ess=me,largest_family=mx,
            worst_step=max(v['fwd_max'] for v in path),prior_check=err.max())
    for key,z in dict(P=p[:,i],f=p[:,i+3],m=y[:,15],K=y[:,16],e=p[:,i+1],alpha=y[:,11+int(k==2)],
                      Gaia=y[:,3]-y[:,2],images=y[:,5]-y[:,4],RV=y[:,7]-y[:,6],
                      log_like_change=y[:,1],Pouter=p[:,0],mA_sys=y[:,9],mB_sys=y[:,10]).items():
        for h,v in zip(('05','16','50','84','95'),frequency(z)):final[key+h]=v
    final.update(p97=np.mean((p[:,i]>=93.)&(p[:,i]<=102.)),p974=np.mean((p[:,i]>96.5)&(p[:,i]<98.5)))
    for cut in [.005,.01,.02,.03,.05]:
        if cut<=d.lo:continue
        g=p[:,i+3]>=cut;f=g.mean()
        final['above%03d'%round(1000*cut)]=f
        final['families%03d'%round(1000*cut)]=len(set(parent[g]))
    name=lab.replace(':','_')+'_'+tag+'_'+str(rep)
    if save:
        S.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
        np.savez_compressed(OUT/(name+'.npz'),x=x,y=y,ancestor=parent,seed=seed)
        write(S/('steps_'+name+'.csv'),path);write(S/('log_'+name+'.csv'),[final])
    print(final,flush=True)
    return final
if __name__=='__main__':
    i=int(sys.argv[1]);cases=sys.argv[2].split(',')
    run(cases[i%len(cases)],i//len(cases)+int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]),sys.argv[7])

