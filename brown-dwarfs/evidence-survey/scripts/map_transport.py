"""Independent normalization of extra orbits using physical coordinates.

On each edge keep the actual wide orbit and existing planets fixed at
insertion. Re-express a draw from the large model in the SMALL model's
chart for the reverse path. This differs from map_edges.py, whose wide
state is adjusted when adding/removing each inner orbit in proposal space.
"""
import sys,os,time,hashlib
os.environ['BD_LINKS']='surface'
from map_fit import *
from ratio import insert,drop,EDGES
from links import transit
from scipy.special import ndtri,ndtr

def logwidth(meta,z,star,known):
    ma,mb,mc=meta[:,4:7].T
    peri=meta[:,0]*(1.-meta[:,1])
    if star:
        bound=.30*(meta[:,2]*(1.-meta[:,3]) if known else peri)
        total=ma
    else:
        bound=.4*peri*np.cbrt(mb/(3.*(ma*MJ+mc)))
        total=mb/MJ
    pm=YR*np.sqrt((bound/(1.+z))**3/total)
    return np.log(np.minimum(1000.,pm)/10.)

class Move:
    def __init__(self,m,low,high,idx):
        self.p=low
        self.m=m
        self.n=m.nw
        self.a,self.b=low.h,high.h
        self.pos=idx
        self.k=self.n+7*idx
        self.star=self.b[idx]=='A'
        self.zero=high.zero[7*idx:7*idx+7]
        self.span=high.span[7*idx:7*idx+7]
        assert self.b[:idx]+self.b[idx+1:]==self.a
        assert abs(self.span[0]-np.log(100.))<1.e-12 and self.p.preset=='base'
    def inverse(self,Uhi,Xhi,Mhi):
        # At fixed noise and all the other physical inner orbits the small
        # chart is affine in eta=(2u-1)/sqrt(1-(2u-1)^2). Evaluate its basis.
        v=drop(Uhi,self.pos,self.n)
        z=Xhi[:,self.k:self.k+7]
        w=logwidth(Mhi,z[:,2],self.star,self.m.known)
        assert (w>0.).all()
        u=(z-self.zero)/self.span
        u[:,0]=(z[:,0]-self.zero[0])/w
        assert (u>0.).all() and (u<1.).all()
        v[:,:self.n]=.5
        def phys():return self.p.batch(v,True)[1][:,:self.n]
        x=phys()
        cols=[]
        for i in range(self.n):
            v[:,i]=.5+.5/np.sqrt(2.)
            cols.append(phys()-x)
            v[:,i]=.5
        c=np.stack(cols,axis=2)
        y=np.linalg.solve(c,(Xhi[:,:self.n]-x)[:,:,None])[:,:,0]
        v[:,:self.n]=.5*(1.+y/np.hypot(1.,y))
        assert (v>0.).all() and (v<1.).all()
        return insert(v,u,0,self.n)
    def evaluate(self,U,i,j,details=False):
        # The proposed seven uniforms are always first among the inner
        # slots. The physical added orbit goes into its correct slot.
        z=self.zero+self.span*U[:,self.n:self.n+7]
        A,X=self.p.batch(drop(U,0,self.n),True)
        ok=np.isfinite(A)
        score=np.full(len(U),-np.inf)
        delta=np.full(len(U),-np.inf)
        base,M=self.m.batch(X[ok],self.a)
        assert (base>-1.e90).all()
        span=logwidth(M,z[ok,2],self.star,self.m.known)
        pick=np.flatnonzero(ok)[span>0.]
        z[pick,0]=self.zero[0]+span[span>0.]*U[pick,self.n]
        H=insert(X[pick],z[pick],self.pos,self.n)
        high,T=self.m.batch(H,self.b)
        assert (high>-1.e90).all() and np.isfinite(high).all()
        # Physical Jacobian of the new conditional log-period coordinate
        # cancels the exact orbit.cpp Hill-prior normalization.
        score[pick]=A[pick]
        hlog=np.log(span[span>0.]/self.span[0])
        delta[pick]=high-base[span>0.]+hlog
        if details:
            cancel=T[:,20]-M[span>0.,20]+hlog
            assert np.max(abs(cancel))<1.e-8
            np.testing.assert_allclose(delta[pick],-.5*(T[:,14:20]-M[span>0.,14:20]).sum(axis=1),
                                       rtol=2.e-9,atol=5.e-7)
            return H,T,pick,np.max(abs(cancel))
        if i==0:return score,delta
        assert i==1 and j==0
        return score+delta,np.where(np.isfinite(delta),-delta,-np.inf)
    def source(self,P,F,n,rng,hi):
        w=probability(F['lw'])
        ix=resamp(w,n,rng)
        U=F['u'][ix]
        q,X=P.batch(U,True)
        assert np.isfinite(q).all()
        np.testing.assert_allclose(X,F['x'][ix],atol=2.e-6,rtol=1.e-9)
        M=F['meta'][ix]
        if hi:
            V=self.inverse(U,X,M)
            H,T,pick,err=self.evaluate(V,0,1,True)
            assert len(pick)==n
            dx=np.max(abs(H-X));dl=np.max(abs(T[:,21]-M[:,21]))
            assert dx<5.e-6 and dl<1.e-4,(dx,dl)
            return V,dict(back_pos=dx,back_ln=dl,back_jac=err,start_ess=ess(w),unique=len(set(ix)))
        extra=rng.uniform(size=(n,7))
        V=insert(U,extra,0,self.n)
        H,T,pick,err=self.evaluate(V,0,1,True)
        # High support covers only the low states admitting at least one
        # allowed period, conditional on eccentricity. Account on both paths.
        a=dict(covered=len(pick)/n,forward_jac=err,base_ess=ess(w),original=len(set(ix)))
        if len(pick)<n:
            V=V[np.r_[pick,rng.choice(pick,n-len(pick))]]
            rng.shuffle(V)
        return V,a

def run(key,which,rep,edge,reverse,n,moves,label,smoke):
    tic=time.time()
    hd,ns=setup(key)
    lo,hi,where=EDGES[edge]
    fold=folder(key,which)
    seed=int.from_bytes(hashlib.sha256(('mpath3'+key+which+str((rep,edge,reverse,label))).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    src=rep%3
    m=Model(hd,data=config_map(key,which,src))
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
    lib.set_hill(m.ptr,.4)
    def fetch(j):
        path,meta=list(list_results(hd,j,[fold]))[src]
        assert int(meta['task'])==5*src+j
        f=np.load(path)
        p=Posterior(m,HOSTS[j],meta['scale'],chart=f['chart'])
        return p,f,meta
    p,a,info=fetch(lo)
    q,b,plus=fetch(hi)
    g=Move(m,p,q,where)
    V,st=g.source(p,a,n,rng,False)
    if reverse or smoke:
        W,back=g.source(q,b,n if reverse else min(n,100),rng,True)
        st.update(back)
        if reverse:V=W
    Z=ndtri(V)
    assert np.isfinite(Z).all()
    Z,ln,e,left=transit(g,Z,int(reverse),1-int(reverse),moves,rng)
    H,T,pick,err=g.evaluate(ndtr(Z),0,1,True)
    assert len(pick)==n
    r=dict(key=key,case=which,hd=hd,label=label,rep=rep,src=src,seed=seed,edge=edge,lo=lo,hi=hi,reverse=int(reverse),
        n=n,moves=moves,steps=e,ancestors=left,check=err,logratio=np.log(st['covered'])+(-ln if reverse else ln),
        nested=plus['logz']-info['logz'],elapsed=time.time()-tic,**st)
    if not reverse:
        for k,c in enumerate(q.h):
            stats=orbit_values(H,T,q.h,g.n,k)
            for z in ['p','m','K','alpha','e']:
                for sig,v in zip(['05','50','95'],np.percentile(stats[z],[5,50,95])):
                    r[c+str(k)+'_'+z+sig]=v
            for ib,(l,h) in enumerate([(141.,144.),(338.,354.),(470.,540.)]):
                r[c+str(k)+'_in'+str(int(l))]=np.mean((stats['p']>=l)&(stats['p']<h))
    print(hd,key,which,seed,edge,int(reverse),e,left,r['logratio'],time.time()-tic,flush=True)
    token='_'.join(map(str,[key,which,label,edge,rep,int(reverse)]))
    write(('mcheck_' if smoke else 'mpath_')+token,[r])

if __name__=='__main__':
    script,tokens,edges,directions,n,moves,label,*extra=sys.argv
    ids=tokens.split(',');es=list(map(int,edges.split(',')));ds=list(map(int,directions.split(',')))
    i=int(os.environ['SLURM_ARRAY_TASK_ID'])
    i,k=divmod(i,len(ids));i,z=divmod(i,len(es));rep,dr=divmod(i,len(ds))
    key,which=ids[k].split('.')
    run(key,which,rep,es[z],ds[dr],int(n),int(moves),label,label.startswith('test'))

