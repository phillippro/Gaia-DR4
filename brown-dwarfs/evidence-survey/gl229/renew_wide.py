"""Gl 229 A in a narrow period window. Independently bridge restored
and mass-tilted wide posteriors to the same physical stellar orbit.
Each forward run begins at the solution WITHOUT that orbit.
"""
import os,sys,time
from pathlib import Path
os.environ.update(GJ_PHASES='all',GJ_CLOCK='bary',BD_LINKS='more',BD_GL_PROPOSAL='1')
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'scripts'))
import gl_tilt as gt
import draws as dr
from links import transit
from gl_anchors import Anchors,K,Model,HOSTS
from ratio import insert,drop
from scipy.special import ndtr,ndtri,logsumexp
import numpy as np
store=dr.O/'renewal'
true=gt.recover
def normalized(v):return np.exp(v-logsumexp(v))
def fold(u,eps,inverse=False):
    if eps==0.:return u,np.zeros(len(u))
    z=2.*u-1.;a=np.log1p(1./eps)
    if inverse:
        t=np.log1p((1.-abs(z))/eps)
        y=np.sign(z)*(1.-t/a)
    else:
        t=a*(1.-abs(z))
        y=np.sign(z)*(1.-eps*np.expm1(t))
    return .5*(y+1.),np.log(a*eps)+t
class Paths:
    def __init__(self,m,chart,scale,eps,bias):
        self.m=m
        self.n=m.nw;self.eps=eps
        self.scale=scale;self.history=[]
        cls=gt.Tilt if bias else Anchors
        self.low=cls(m,'',scale,'none_none_main',chart)
        self.high=cls(m,'A',scale,'c_none_main',chart)
    def move(self,U):
        V=U.copy()
        V[:,self.n+3],w=fold(V[:,self.n+3],self.eps)
        return V,w
    def evaluate(self,U,i,j,full=False):
        V,w=self.move(U)
        low=self.low.batch(drop(U,0,self.n))
        large,x=self.high.batch(V,True);large+=w
        a,b=(large,low) if i else (low,large)
        ok=np.isfinite(a)&np.isfinite(b)
        delta=np.full(len(U),-np.inf);delta[ok]=b[ok]-a[ok]
        if full:return a,delta,V,x,w
        return a,delta
def get_base(j,r):
    (fn,z),=dr.list_results(K,j,[gt.folder(r)])
    data=true(j,r)
    with np.load(fn) as g:
        return z,data,g['u'],g['chart']
def path(r,ali,branch):
    return store/f'star_{r}_{ali}_{branch}.npz'
def run(r,n,moves,branch,ali,test):
    tic=time.time()
    reverse=int(branch.startswith('rev'));bias=int(not branch.endswith('raw'))
    idx={'tilt':1,'raw':2,'revtilt':3,'revraw':4}[branch]
    seed=7819253+ali*30187+idx*407+r
    rng=np.random.default_rng(seed)
    eps=[0.,.001,.000025][ali]
    info,(X,H,raw,prop,Z,g),u,chart=get_base(reverse,r)
    m=Model(K);q=Paths(m,chart,info['scale'],eps,bias)
    ix=dr.resamp(prop if bias else raw,n,rng)
    if reverse:
        U=u[ix].copy()
        U[:,m.nw+3],_=fold(U[:,m.nw+3],eps,True)
        j0=q.move(U)[1]
    else:
        U=insert(u[ix],rng.uniform(size=(n,7)),0,m.nw);j0=np.zeros(n)
    L,B,V,states,w=q.evaluate(U,reverse,1-reverse,True)
    sub=X[ix]
    if reverse:check=abs(states-sub).max()
    else:check=abs(q.low.batch(drop(U,0,m.nw),True)[1]-sub).max()
    assert check<3.e-6
    with np.load(next(dr.list_results(K,reverse,[gt.folder(r)]))[0]) as bb:
        log=bb['logl'];sel=bb['logwt']-logsumexp(bb['logwt'])>-70.
        assert len(log[sel])==len(u)
        compare=abs(log[sel][ix]-(L+(1.-bias)*gt.tilt(sub[:,7])-j0)).max()
    assert compare<5.e-6,compare
    keep=np.isfinite(B)
    assert keep.mean()>.9001 or reverse,keep.mean()
    retained=keep.mean()
    dx=np.abs(fold(V[:,m.nw+3],eps,True)[0]-U[:,m.nw+3]).max()
    assert dx<1.e-8
    start=np.flatnonzero(keep)
    starter=start if len(start)==n else rng.choice(start,n)
    alt=ndtri(U[starter])
    print('ready',r,n,branch,ali,retained,compare,time.time()-tic,flush=True)
    result,val,steps,parents=transit(q,alt,reverse,1-reverse,moves,rng)
    change=val+np.log(retained)
    end=ndtr(result)
    final,w=q.move(end)
    if reverse:final=drop(final,0,m.nw)
    endpoint=q.low if reverse else q.high
    l,x=endpoint.batch(final,True);_,meta=m.batch(x,HOSTS[1-reverse])
    assert min(l)>-1.e90
    A=gt.tilt(x[:,7])
    # Correct both the original and the new mass window before
    # comparing the evidence of the unconstrained orbital models.
    other=(logsumexp(-A)-np.log(n)) if bias else (np.log(n)-logsumexp(A))
    from_z=Z-g*bias
    z=from_z+change+other*bias
    gain=(z-Z)*(1.-2.*reverse)
    disp=normalized(-A*bias);f=normalized(A*(1.-bias))
    parent=ix[starter[q.parents]];W=np.bincount(parent,weights=disp)
    key=dict(r=r,ali=ali,eps=eps,bias=bias,branch=branch,seed=seed,n=n,moves=moves,steps=steps,
       low_chart=check,retained=retained,inverse=dx,init=compare,mode=1-reverse,
       original_Z=Z,final_Z=z,basic=(1.-2.*reverse)*change,ln=gain,tilt0=g,tilt1=other,
       start_ess=dr.ess(prop if bias else raw),ess=dr.ess(disp),weight_max=max(disp),
       tilt_ess=dr.ess(f),parents=parents,groups=dr.ess(W),max_parent=max(W),elapsed=time.time()-tic)
    for label,a in [('mass',meta[:,5]),('ma',meta[:,4]),('plx',meta[:,7])]:
        for tag,y in zip(['16','50','84'],dr.quant(a,disp,[.16,.5,.84])):key[label+tag]=y
    if not reverse:
        o=dr.orbit_values(x,meta,'A',m.nw,0)
        for label in ('p','e','m','K','alpha','i'):
            for t,y in zip(['05','16','50','84','95'],dr.quant(o[label],disp,[.05,.16,.50,.84,.95])):
                key[label+t]=y
        key['near']=disp@(abs(x[:,m.nw+3])>np.cos(np.deg2rad(5.)))
    for u0,k in [(disp,'wide'),(f,'tilt')]:
        key[k+'_below70']=u0@(x[:,7]<70.)
        for mid,w0,name in [(67.38,.82,'low'),(69.78,.93,'mid')]:
            key[k+'_'+name]=np.log(u0@np.exp(-.5*((x[:,7]-mid)/w0)**2))
    if not test:
        store.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(path(r,ali,branch),x=x,meta=meta,raw=disp,prop=f,z=z,g=other,seed=seed,
             u=final,chart=chart,scale=info['scale'],parent=parent,logchange=gain,src=Z)
    name=('gl_rtest'if test else 'gl_renew')+f'_{branch}_{ali}_{r}'
    dr.write(name,[key]);dr.write(name+'_path',[dict(seed=seed,k=i,beta=v[0],ln=v[1],parents=v[2],
          extra=v[3],whole=v[4],wide=v[5],noise=v[6])for i,v in enumerate(q.history)])
    print('done',key,flush=True)
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    test,branch,ali,n,steps=sys.argv[1:6]
    tasks=[(a,int(b),c) for a in branch.split(',') for b in ali.split(',') for c in range(4)]
    tag,x,r=tasks[i]
    run(r,int(n),int(steps),tag,x,test=='test')

