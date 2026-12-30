"""Direct forward/reverse normalizing-constant checks between nested physical models.
Interpolate on the common unit cube, starting from an independently fitted endpoint.
No evidence returned here uses the endpoint estimates of log Z.
"""
from ratio import *
from bridge import eff,stratified
from scipy.special import ndtr,ndtri
from sample import save
def particles(k,model,folder,n,rng):
    path,info=next(list_results(k,model,[folder]))
    with np.load(path) as a:
        w=probability(a['lw'])
        U=a['u'][resamp(w,n,rng)]
        return U,a['chart'],info['scale']
def path(k,edge,reverse=False,n=4096,moves=18,rep=0):
    t0=time.time()
    m=Model(k);lo,hi,pos=EDGES[edge];j=hi if reverse else lo
    folder=(['slice','main'] if reverse else ['main','slice'])[rep%2]
    seed=(20281101+int(k)+edge*100011+int(reverse)*51007+rep*730209)
    rng=np.random.default_rng(seed)
    U,chart,scale=particles(k,j,folder,n,rng)
    if not reverse:U=insert(U,rng.random((n,7)),pos,m.nw)
    low=Posterior(m,HOSTS[lo],scale=scale,chart=chart)
    high=Posterior(m,HOSTS[hi],scale=scale,chart=chart)
    def scores(U,p0=None):
        down=low.batch(drop(U,pos,m.nw)) if p0 is None else p0
        up=high.batch(U)
        return down,up
    Z=ndtri(U);down,up=scores(U)
    assert np.isfinite(up if reverse else down).all()
    calls=n*2;temps=[0.];logr=0.;ancestry=np.arange(n)
    direction=-1 if reverse else 1
    v=m.nw+pos*7
    groups=[np.arange(v,v+7),np.arange(high.dim),np.arange(m.nw),np.arange(high.q,high.dim)]
    # More frequent updates of the additional period and orbital orientation.
    pattern=[0,1,2,3,0,1,0,0,2,3]
    scales=np.ones(len(groups))
    tick=time.time()
    for step in range(100):
        b=temps[-1]
        if b>=1.:break
        D=direction*(up-down)
        valid=np.isfinite(D)
        if valid.mean()<.76:
            # Allow hard support changes at the endpoint. This records the lost prior mass.
            assert step==0
            ix=stratified(np.where(valid,0.,-np.inf),rng)
            logr+=np.log(valid.mean())
            Z=Z[ix];up=up[ix];down=down[ix];D=D[ix];ancestry=ancestry[ix]
        if eff(D*(1.-b))>.74:nextb=1.
        else:
            left=b;right=1.
            for _ in range(57):
                mid=(left+right)/2.
                if eff(D*(mid-b))>.74:left=mid
                else:right=mid
            nextb=left
        assert nextb>b
        lw=(nextb-b)*D
        logr+=logsumexp(lw)-np.log(n)
        T=(1.-nextb if reverse else nextb)
        ix=stratified(lw,rng)
        Z,up,down,ancestry=Z[ix],up[ix],down[ix],ancestry[ix]
        temps.append(nextb)
        accept=np.zeros((len(groups),2))
        L=up if T==1. else down if T==0. else (1.-T)*down+T*up
        for r in range(moves):
            g=pattern[r%len(pattern)]
            ids=groups[g];d=len(ids)
            order=rng.permutation(n);half=n//2
            kind=(r+step)%4
            for a,c in [(order[:half],order[half:]),(order[half:],order[:half])]:
                trial=Z[a].copy();P=trial[:,ids];dlp=0.
                if g==0 and r%10==0:
                    # Exact refresh from the unseen prior at the low-model endpoint.
                    Y=rng.normal(size=P.shape)
                elif g==0 and (r%10==7):
                    # Resolve narrow aliases with a symmetric physical-frequency perturbation.
                    p=ndtr(P)
                    freq=np.exp(-np.log(10.)-np.log(100.)*p[:,0])
                    fp=freq+rng.normal(size=len(freq))*rng.choice([.001,.01,.1,1.])/np.ptp(m.d['tg'])
                    bad=(fp<.001)|(fp>.1)
                    fp[bad]=freq[bad]
                    p[:,0]=(-np.log(fp)-np.log(10.))/np.log(100.)
                    dlp=np.log(freq/fp) # target density df/f for a symmetric proposal in f
                    p[:,4:7]=(p[:,4:7]+.008*rng.normal(size=(len(a),3)))%1.
                    Y=ndtri(np.clip(p,1.e-14,1.-1.e-14))
                elif kind==2:
                    v0=min(.94,1.7*scales[g]/np.sqrt(d))
                    Y=P*np.sqrt(1.-v0**2)+v0*rng.normal(size=P.shape)
                else:
                    left=rng.integers(half,size=half)
                    right=(left+rng.integers(1,half,size=half))%half
                    diff=Z[np.ix_(c[left],ids)]-Z[np.ix_(c[right],ids)]
                    Y=P+2.38/np.sqrt(2.*d)*scales[g]*rng.uniform(.7,1.1)*diff+.0001*rng.normal(size=P.shape)
                    dlp=.5*((P*P).sum(1)-(Y*Y).sum(1))
                trial[:,ids]=Y
                A,B=scores(ndtr(trial),down[a] if g==0 else None)
                calls+=len(a)*(1 if g==0 else 2)
                R=B if T==1. else A if T==0. else A*(1.-T)+B*T
                ok=np.log(rng.random(len(a)))<R-L[a]+dlp
                ii=a[ok];Z[ii]=trial[ok];down[ii]=A[ok];up[ii]=B[ok];L[ii]=R[ok]
                accept[g]+=[ok.sum(),len(ok)]
        fraction=accept[:,0]/np.maximum(1.,accept[:,1])
        scales=np.clip(scales*np.exp(.7*(fraction-.29)),.24,1.38)
        if time.time()-tick>45.:
            print(k,edge,reverse,step,round(T,5),round(direction*logr,4),np.round(fraction,2),flush=True);tick=time.time()
    assert temps[-1]==1.
    target=low if reverse else high
    U=ndtr(Z)
    if reverse:U=drop(U,pos,m.nw)
    ll,X=target.batch(U,True)
    assert np.allclose(ll,L)
    _,M=m.batch(X,target.h)
    summary=dict(hd=k,lo=lo,hi=hi,rev=int(reverse),rep=rep,seed=seed,N=n,moves=moves,ln_ratio=direction*logr,
        ntemp=len(temps)-1,nancestor=len(np.unique(ancestry)),ncall=calls,wall=time.time()-t0)
    if 'B' in target.h:
        ind=target.h.index('B');p=M[:,8+ind*3]
        summary.update(p470_540=np.mean((p>=470)&(p<=540)),near277=np.mean(abs(p/277.59-1)<.05))
    out=O/'switch';out.mkdir(exist_ok=True,parents=True)
    name=f'switch_{k}_{edge}_{int(reverse)}_{rep}'
    write(name,[summary]);save(out/(name+'.npz'),x=X,meta=M,temps=np.array(temps),ancestry=ancestry)
    print('DONE',summary,flush=True)
if __name__=='__main__':
    i=int(sys.argv[1])
    path(IDS[i%6],i//6%5,bool((i//30)%2),*[int(x) for x in sys.argv[2:]])

