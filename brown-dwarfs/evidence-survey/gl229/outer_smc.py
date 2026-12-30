"""Use the measured A and historical B-A data to propose *continuous*
wide orbits, instead of repeatedly selecting a single outer draw.

Start with a sample from the restored wide posterior and add a free
circumbinary prior. Anneal to a guide containing the reflex in imaging
and a proxy for the inner mass constraint. Restore both factors and
the normalization before any data from the resolved pair are scored.
This proposal only uses the survey image covariance. The final image
likelihood always uses the original dated observations and closure phases.
"""
import guide_stage as gg
from guide_stage import bp,a,cm,hist,np,time,sys,patch
from gl_anchors import Anchors
from links import transit
from scipy.special import ndtri,ndtr
from joint import lib,ptr,ct,addr,dbl
from ratio import insert,drop
from pathlib import Path
O=bp.D.parent/'outputs'/'outer_smc'
lib.gl_proposal.argtypes=[ptr,ct.c_int,ct.c_int,ct.c_int,ct.c_char_p,ptr,ptr,dbl,ptr]
lib.gl_proposal.restype=None
def score(mass):
    # Full-support tempering function. This quantity is exactly divided
    # out for each draw. It is not a second measurement of M_Ba + M_Bb.
    return np.logaddexp(np.log(.0004),-.5*((mass-67.45)/1.12)**2)
def path(mode,rep,run,tag):
    return O/f'propose_{tag}_{mode}_{rep}_{run}.npz'
class Joined:
    def __init__(self,p):
        self.p=p
        self.n=p.q
        self.m=p.m
        self.history=[]
        self.h=p.h+'B'
        self.outer=Anchors(p.m,self.h,p.s,('c_none_main' if p.h else 'none_none_main'),chart=p.chart)
    def evaluate(self,u,first,last,check=False):
        v=self.p.maps(drop(u,len(self.p.h),self.p.n))
        e=self.outer.maps(u)[:,self.n:self.n+7].copy()
        out=np.empty((len(u),3))
        lib.gl_proposal(self.p.prop,len(u),v.shape[1],self.n,self.p.code,addr(v),addr(e),self.p.s,addr(out))
        low,delta,inner=out.T
        good=low>-1.e90
        if check:
            same,X=self.p.batch(drop(u,len(self.p.h),self.p.n),True)
            assert good.all()
            np.testing.assert_allclose(low,same,atol=1.e-6,rtol=1.e-10)
            A,M=self.m.batch(X,self.p.h)
            H=insert(X,e,len(self.p.h),self.p.n)
            B,T=self.m.batch(H,self.h)
            np.testing.assert_allclose(B-A,delta,atol=1.e-6,rtol=1.e-10)
            np.testing.assert_allclose(inner,T[:,5]*(1.-np.exp(e[:,1])),atol=1.e-8)
            np.testing.assert_allclose(M[:,15:21],T[:,15:21],atol=1.e-8)
            assert np.all(np.exp(e[:,0])<=1000.+1.e-10)
            peri=(np.exp(e[:,0])/12.1346)**(2./3.)*(M[:,5]/inner)**(1./3.)*(1.-e[:,2])
            assert np.min(peri)>3.-1.e-10
            return X,M,e,delta,inner,np.max(np.abs(B-A-delta))
        return np.where(good,low,-np.inf),np.where(good,delta+score(inner),-np.inf)
def smc(mode,rep,run,n,moves,tag):
    tic=time.time();bp.exact()
    m=bp.dy.Model(bp.K);h=bp.dy.HOSTS[mode]
    seed=57833181+mode*700+rep*30+run+100000*(tag=='pilot')+200000*(tag=='factors9')+300000*(tag=='factors10')
    rng=np.random.default_rng(seed)
    original,M,w,_,baseZ,_=a.gt.recover(mode,rep)
    (fn,meta),=bp.dy.list_results(bp.K,mode,[a.gt.folder(rep)])
    ii=bp.dy.resamp(w,n,rng)
    with np.load(fn) as d:
        u=d['u'][ii]
        p=Anchors(m,h,meta['scale'],meta['preset'],chart=d['chart'])
        U=insert(u,rng.uniform(size=(n,7)),mode,m.nw)
    q=Joined(p)
    X,_,_,_,_,err=q.evaluate(U,0,1,True)
    np.testing.assert_allclose(X,original[ii],atol=2.e-6,rtol=1.e-9)
    val,ratio=q.evaluate(U,0,1)
    assert np.isfinite(val+ratio).all()
    total=bp.logsumexp(ratio)-np.log(n)
    print('ready',mode,rep,n,err,total,1./np.sum(bp.dy.probability(ratio)**2),time.time()-tic,flush=True)
    Z,gain,steps,nanc=transit(q,ndtri(U),0,1,moves,rng)
    x,m0,e,dr,mass,err2=q.evaluate(ndtr(Z),0,1,True)
    P=np.exp(e[:,0]);f=np.exp(e[:,1]);B=m0[:,5]
    stage=gain-dr-score(mass)
    assert np.isfinite(stage).all()
    anc=ii[q.parents]
    unique=len(set(anc))
    key=f'_{tag}_{mode}_{rep}_{run}'
    row=dict(tag=tag,mode=mode,rep=rep,run=run,n=n,seed=seed,moves=moves,baseZ=baseZ,steps=steps,parents=nanc,
             initial=len(set(ii)),ancestors=unique,distinct=len(np.unique(x,axis=0)),proxy=gain,direct=total,
             direct_ess=1./np.sum(bp.dy.probability(ratio)**2),duration=time.time()-tic,
             max_error=max(err,err2),P50=np.median(P),m50=np.median(B*f),M50=np.median(B),
             image50=np.median(dr),penalty50=np.median(score(mass)),undo50=np.median(stage))
    np.testing.assert_allclose(stage+dr+score(mass),gain,rtol=1.e-10,atol=1.e-10)
    O.mkdir(exist_ok=True,parents=True)
    dest=path(mode,rep,run,tag)
    np.savez_compressed(dest,x=x,sel=anc,e=e,stage=stage,gain=gain,baseZ=baseZ,delta=dr,
                         mass=mass,total=B,plx=m0[:,7],parent=q.parents,n=n,seed=seed,run=run)
    bp.write('outer_diag'+key,[row])
    bp.write('outer_steps'+key,[dict(step=j,beta=v[0],gain=v[1],parents=v[2],extra=v[3],full=v[4],before=v[5],noise=v[6])
                               for j,v in enumerate(q.history)])
    print('done',row,flush=True)
def firststage(tag,nset):
    def assemble(rng,m,p,mix,ph,rv,j,part,rep,sat,n,b):
        entries=[]
        assert sat==1 and j in (0,1) and n==b
        for z in range(nset):
            with np.load(path(j,rep,z,tag)) as d:entries.append({k:d[k] for k in d.files})
        assert len({int(v['seed']) for v in entries})==nset
        base,={float(v['baseZ']) for v in entries}
        assert all(int(v['n'])*nset==n for v in entries)
        assert base==a.gt.recover(j,rep)[4]
        # Equal weights per Monte Carlo repetition, including each
        # path's own estimated normalizer in every importance weight.
        ix=rng.permutation(n)
        D={k:np.concatenate([v[k] for v in entries])[ix] for k in ('x','sel','e','stage','delta','mass','total','plx')}
        gain=np.repeat([v['gain'] for v in entries],n//nset)[ix]
        X=D['x'];h=bp.dy.HOSTS[j];k=9+7*j
        o=D['e'];t=D['total'];plx=D['plx']
        y=bp.predict(m,X,h,m.d['ti'])[:,:,:2].reshape(n,20)
        V=np.concatenate([bp.dy.predict(m,u,h,bp.tr)[2][:,:,2] for u in np.array_split(X,max(n//768,1))])
        cb=bp.dy.additional(m.d['ti']-m.ref,o,t/bp.MJ,plx,False)[:,:,:2].reshape(n,20)
        vc=V+bp.dy.additional(bp.tr-m.ref,o,t/bp.MJ,plx,False)[:,:,2]
        likelihood,stats=m.batch(X,h)
        old=-.5*(stats[:,14]+stats[:,17])
        assert min(likelihood)>-1.e85
        np.testing.assert_allclose(gain-D['stage'],D['delta']+score(D['mass']),atol=1.e-10)
        for i in range(12):
            c,res,ref=ph.base(X[i,k:],y[i])
            assert abs(ref-old[i])<1.e-6
            comp=bp.im_ll(m.d['ci']+c-ph.raw['ci'],y[i]+cb[i]-m.d['xy'])-ref
            assert abs(D['delta'][i]-comp)<1.e-6
        return dict(X=X,sel=D['sel'],total=t,plx=plx,mass=D['mass'],im0=y,wide=V,vc=vc,sat=o,cb=cb,logold=old,
             stage=D['stage'],predictive=D['delta']+score(D['mass']),ix=ix,smc_normalizer=gain),base,len(np.unique(D['sel']))
    return assemble
def resolve(mode,rep,it,n,nset,tag):
    # The proposals for 0 and 300 m/s share the same initial trajectories,
    # then have independent selections and independent full integrations.
    # Their contributions form a partition of unity in common_error.py.
    b=n*nset
    for name in ('base','shared'):
        with patch.object(a,'original_stage',firststage(tag,nset)):
            gg.sample(name,mode,rep,it,b,1,1,False)
        with np.load(bp.saved/(hist.name(name,mode,rep,1,it)+'.npz')) as saved:
            assert saved['smc_normalizer'].shape==(b,)
    cm.work('base',mode,rep,1,it)
if __name__=='__main__':
    _,i,cmd,tag,nset,n,moves,it=sys.argv
    nset,n,moves,it=map(int,[nset,n,moves,it])
    if cmd=='draw':
        u,r=divmod(int(i),nset);rep,m=divmod(u,2)
        smc(m,rep,r,n,moves,tag)
    elif cmd=='resolve':
        rep,m=divmod(int(i),2)
        resolve(m,rep,it,n,nset,tag)
    else:raise ValueError(cmd)

