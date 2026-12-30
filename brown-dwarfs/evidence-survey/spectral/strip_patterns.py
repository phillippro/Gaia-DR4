"""Can any four-strip pattern reproduce the observed CD-35 B signatures?

These are fitted counterexamples, selected using the measured amplitudes.
Use hot and cold weights whose sum is the total brightness perturbation.
Require *both* weights to be non-negative at every measured date.
"""
import sys,numpy as np
from scipy.optimize import linprog,lsq_linear
from scipy.linalg import null_space
from scipy.stats import f
import strip_more as st
from strip_insert import A,TEMP,K,BASE,bg,N,run,eligible
from functools import lru_cache
from pathlib import Path
ROOT=st.sm.OUT/'patterns'
KEYS=st.COLS
MODES=['emp']+st.ALT
def row(x):return np.array([float(x[k])for k in KEYS])
def measured(mode,mask):
    data=bg.read(BASE/f'series_{mask:02d}.csv')
    rows=[q for q in data if q['tag']=='base']
    t=bg.col(rows,'bjd');g=bg.col(rows,'demeaned')
    Y=np.stack([row(x)for x in rows])
    def at(tag):
        a=[q for q in data if q['tag']==tag];assert np.all(t==bg.col(a,'bjd'))
        return np.stack([row(x)for x in a])
    def diff(tag):return (at('p'+tag)-at('n'+tag))*.5
    label=rows[0]['mask']
    def project(name):return diff(name)
    if mode!='emp':
        piece=bg.read(st.ROOT/mode/'waves_gray0.csv')
        def project(name):
            x=[q for q in piece if q['name']==name and q['mask']==label]
            assert np.all(t==bg.col(x,'bjd'))and len(x)==22
            return np.stack([row(v)for v in x])
    gray=np.stack([project('gray'+str(i))/A for i in range(4)],axis=2)
    heat=np.stack([project('thermal'+str(i))*TEMP/A for i in range(4)],axis=2)
    return t,g,Y,diff('move')/K,gray,heat,label
def operators(g,Y,D,G,T,subset):
    good=np.ones(len(Y),bool);X=[np.ones(len(Y))]
    if subset=='no_low':good[np.argsort(g)[:4]]=False
    if subset.startswith('drop'):good[int(subset[4:])]=False
    Z=np.stack(X+[g],axis=1)[good];H=np.linalg.pinv(Z);h=H[-1]
    res=Y[good]-Z@H@Y[good]
    V=res.T@res*(h@h)/(sum(good)-len(H))
    return h@Y[good],V,h@D[good],np.einsum('a,abc->bc',h,G[good]),np.einsum('a,abc->bc',h,T[good])
def matrix(G,T,m):
    if m=='gray':return G,lambda x:(x,0.*x)
    if m=='heat':return T,lambda x:(0.*x,x)
    if m=='patch':
        # In each strip the hot and cool contributions relative to their
        # original values are 1+p(g+c) and 1+p(g-c), respectively.
        return .5*np.c_[G+T,G-T],lambda x:((x[:4]+x[4:])*.5,(x[:4]-x[4:])*.5)
    raise ValueError(m)
def least(M,v,u=None):
    # Exact central fit by a minimum uniform bound on the absolute
    # contrast of either contribution. Independent dual certificate.
    n=M.shape[1];U=np.vstack([np.eye(n),-np.eye(n)])
    q=0. if u is None else 1.
    W=M.copy();w=v.copy()
    if u is not None:
        J=null_space(u[None]).T
        W=J@M;w=J@v
    L=len(w)
    if L>n:return None
    c=np.r_[np.zeros(n),1.]
    r=linprog(c,A_ub=np.c_[U,-np.ones(2*n)],b_ub=np.zeros(2*n),
              A_eq=np.c_[W,np.zeros(L)],b_eq=w,bounds=(None,None),method='highs')
    if not r.success:
        assert r.status in (2,4)
        return None
    x=r.x[:-1]
    grad=W.T@r.eqlin.marginals
    dual=abs(r.eqlin.marginals@w-r.fun)
    assert sum(abs(grad))<=1.+.0001 and dual<.0001*(1.+r.fun)
    vel=0. if u is None else u@(v-M@x)/(u@u)
    eff=M@x-v if u is None else M@x+u*vel-v
    err=max(max(abs(eff)),max(abs(x))-r.fun)
    assert err<1.e-4*(1.+r.fun),err
    return x,vel,r.fun,dual,err
def approximate(M,v,bound,u):
    J=np.eye(len(v)) if u is None else null_space(u[None]).T
    W=J@M;w=J@v
    r=lsq_linear(W,w,bounds=(-bound,bound),method='bvls',tol=1.e-12,max_iter=2000)
    x=r.x;b=W@x-w;g=W.T@b
    # Check both the optimality conditions and a global lower bound.
    gap=g@x+bound*sum(abs(g));d=b@b
    if gap>1.e-5*(1.+d):
        r=lsq_linear(W,w,bounds=(-bound,bound),method='trf',tol=1.e-13,max_iter=2000)
        x=r.x;b=W@x-w;g=W.T@b
        gap=g@x+bound*sum(abs(g));d=b@b
    assert gap<1.e-5*(1.+d) and np.max(abs(x))<=bound+1.e-7,(r,gap)
    vel=0. if u is None else u@(v-M@x)/(u@u)
    return x,vel,d,gap
@lru_cache(None)
def ellipse(n,k):
    m=n-2
    return k*m/(m-k+1.)*f.isf(.05,k,m-k+1.)
def fit(meta,power,op,exact,limited,full):
    b,V,D,G,T=op
    schemes={'rigid_odd':[0,7],'plus_T':[0,7,2],'five':[1,2,3,4,7],'all':[1,2,3,4,5,6,7]}
    if not full:schemes={k:q for k,q in schemes.items()if k in ('rigid_odd','plus_T','all')}
    for group,idx in schemes.items():
        W=np.linalg.inv(np.linalg.cholesky(V[idx][:,idx]))
        u=W@D[idx]
        ci=ellipse(meta['n'],len(idx))
        for form in (['gray','heat','patch']if full else ['gray','patch']):
            M,back=matrix(G,T,form)
            R=W@M[idx]
            for scenario in (['no','free','rigid','published']if full else ['no','published']):
                base={'no':0.,'free':0.,'rigid':.2218105763704646,'published':K}[scenario]
                d=W@b[idx]-base*u
                direction=u if scenario=='free'else None
                res=least(R,d,direction)
                lab=dict(**meta,channels=group,mode=form,motion=scenario,el95=ci,peakphase=power,point_error=d@d)
                def info(x,motion):
                    a,c=back(x);q=max(abs(a)+abs(c))
                    assert abs(q-max(abs(x)))<1.e-6
                    r=b-D*motion-M@x
                    return dict(**lab,peak=q,worst=power*q,K=motion*1.e3,
                           **{'g'+str(j):v for j,v in enumerate(a)},**{'c'+str(j):v for j,v in enumerate(c)},
                           **{'diff_'+key:v for key,v in zip(KEYS,r)})
                if res is not None:
                    x,k,z,dual,error=res
                    exact.append(dict(**info(x,base+k),dual=dual,check=error))
                if (not full and form!='patch')or(group=='five'and form!='patch'):continue
                for limit in ([.1,.2,.3,.5,.7,.999]if full else [.3,.5,.999]):
                    x,k,loss,gap=approximate(R,d,limit/power,direction)
                    assert loss<=lab['point_error']+1.e-5
                    limited.append(dict(**info(x,base+k),limit=limit,loss=loss,gap=gap))
def solve(mode):
    out=ROOT/mode;out.mkdir(exist_ok=True,parents=True)
    exact=[];limited=[]
    for j in range(6):
        t,g,y,d,G,T,mask=measured(mode,j)
        sub=['full']+(['no_low']+['drop%d'%i for i in range(22)] if j==0 else [])
        for subset in sub:
            op=operators(g,y,d,G,T,subset)
            m=22-(4 if subset=='no_low'else int(subset!='full'))
            fit(dict(source=mode,mask=mask,subset=subset,n=m),max(abs(g)),op,exact,limited,subset=='full'and j==0)
        print(mode,mask,len(exact),len(limited),flush=True)
    for k,rows in [('exact',exact),('limited',limited)]:bg.save(out/f'{k}.csv',rows)
if __name__=='__main__':
    i=int(sys.argv[1]);action=sys.argv[2]
    if action=='solve':solve(MODES[i])
