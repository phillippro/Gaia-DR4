"""Absolute integration against a binary-only reference for ε Indi.

Each realization starts at the no-satellite posterior and draws a physical
satellite from its normalized prior. Use two deterministic translations for
overlap. One moves the four nonlinear binary elements, the second the five
Gaussian sky variables. Neither uses the realization it moves. The final
likelihood uses a fresh IAS15 integration at the translated physical orbit.
The analytically integrated frame and colour coefficients stay marginalized.
A noninteracting control uses the same mapping and the same random points.
"""
from interact import *
from scipy.special import logit

def trial(a,d,x,m,j,quad,physical=True,eps=1.e-9):
    if physical:
        args=setup(a,j,eps)
        return distortion(args[0],d,quad,a,x,m,j,True),args
    # Evaluate an analytic satellite, with the outer motion unchanged.
    ix=13+7*(j-1)
    probe=x.copy()
    probe[ix+3]=a['frac']*m[14]/275.*np.cbrt(m[3+j]/60.)
    H,y=design(d,x,0)
    t,b=design(d,probe,j)
    L=np.linalg.cholesky(errors(d,x[4:8]))
    dz=y-b
    w0,w1=solve_triangular(L,np.c_[y-H@m[18:],dz],lower=True).T
    Q=np.linalg.qr(solve_triangular(L,H,lower=True))[0]
    def orth(v):return v-Q[:,:6]@(Q[:,:6].T@v)
    r,z=orth(w0),orth(w1)
    return dict(arc_ok=1,dz=dz,w0=w0,w1=w1,delta_log=r@z-.5*(z@z)),None

def data_at(h,j,x,frac,quad,physical=True,eps=1.e-9):
    ll,m=h.many(x[None],0);m=m[0]
    if ll[0]<-1.e80:return None,None,None
    a=convert(j,x,m,0)
    a['frac']=frac
    r,args=trial(a,h.d,x,m,j,quad,physical,eps)
    return r,args,m

def jump(h,j,x,frac,quad,physical):
    # Hold the four noise hyperparameters and satellite elements fixed.
    p=x.copy();p[:4]=h.center;p[8:13]=0.
    r,_,m=data_at(h,j,p,frac,quad,physical)
    if r is None or not r['arc_ok']:return np.zeros(4)
    W=np.linalg.cholesky(errors(h.d,x[4:8]))
    H,y=design(h.d,p,0)
    mat=[]
    for v in np.eye(4,len(x))*1.e-6:
        dH=design(h.d,p+v,0)[0]-design(h.d,p-v,0)[0]
        mat.append((dH@m[18:])/2.e-6)
    F=solve_triangular(W,np.column_stack([H]+mat),lower=True)
    Q,R=np.linalg.qr(F)
    raw=-np.linalg.solve(R,Q.T@r['w1'])[-4:]
    # A failed or highly distorted reference is not a zero-density event.
    # Use the identity if the predicted displacement is outside this range.
    if np.max(abs(raw)/(hi-lo))>.04:return np.zeros(4)
    return raw*(hi-lo)/((h.center-lo)*(hi-h.center))
def move(u,step):
    t=(u-lo)/(hi-lo)
    assert min(t)>0. and max(t)<1.
    p=expit(logit(t)+step)
    return lo+(hi-lo)*p,np.log((p*(1.-p))/(t*(1.-t))).sum()
def project(h,j,x,step,frac,quad,physical):
    z=x.copy();z[:4],lj=move(x[:4],step)
    y=z.copy();y[8:13]=0.
    r,_,m=data_at(h,j,y,frac,quad,physical)
    if r is not None and r['arc_ok']:
        L=np.linalg.cholesky(errors(h.d,z[4:8]))
        H=design(h.d,z,0)[0];Q,R=np.linalg.qr(solve_triangular(L,H,lower=True))
        v=-(Q*np.sign(R.diagonal())[None,:])[:,6:].T@r['w1']
        if np.linalg.norm(v)<80.:z[8:13]+=v
    return z,lj
def direct_check(h,j,x,m,z,v,r,lj):
    W=np.linalg.inv(np.linalg.cholesky(errors(h.d,x[4:8])))
    def sky(a,b,dz):
        H,y=design(h.d,a,0)
        F=W@H
        Q,R=np.linalg.qr(F)
        w=W@(y-H@b[18:]-dz);g=w-Q[:,:6]@(Q[:,:6].T@w)
        return b[2]-np.log(abs(R.diagonal())).sum()-.5*g@g
    return sky(z,v,r['dz'])-sky(x,m,0.)+lj
def one(h,j,x,m,frac,quad,physical,years,verify,mode,mass=None):
    step=jump(h,j,x,frac,quad,physical) if mode=='free' else np.zeros(4)
    z,lj=project(h,j,x,step,frac,quad,physical)
    o=dict(keep=0,out='range',dx=np.linalg.norm(z[8:13]-x[8:13]),shift=np.linalg.norm(step),jac=lj)
    # Fixed-mass subintervals have their own normalized prior. Evaluate
    # their exact mass fraction only at the translated binary mass. The
    # preceding shift must use a constant anchor, independent of the draws.
    actual=frac
    if mass is not None:
        probe,ref=h.many(z[None],0)
        if probe[0]<-1.e80:return o
        actual=mass/ref[0,3+j]
        assert .001<actual<1./11.
    r,args,v=data_at(h,j,z,actual,quad,physical)
    if r is None:return o
    if not r['arc_ok']:o['out']='arc';return o
    # The native physical log integrand excludes the original sampling
    # mixture. The difference of standard Gaussian log densities restores
    # the two sky draws before evaluating the Newtonian residual.
    g=.5*(x[8:13]@x[8:13]-z[8:13]@z[8:13])
    logw=lj+v[16]-m[16]+g+r['delta_log']
    assert np.isfinite(logw)
    if mass is not None:o['actual_frac']=actual
    o.update(logw=logw,mass=actual*v[j+3],binary=v[5]/v[4],arc=r['delta_log'],gauss=g)
    if verify:
        alt=direct_check(h,j,x,m,z,v,r,lj)
        o['err']=abs(alt-logw)
        assert abs(alt-logw)<.00009,(alt,logw)
        w=z.copy();w[8:13]=x[8:13]
        w[:4],lj2=move(z[:4],-step)
        assert np.max(abs(w-x))<1.e-11 and abs(lj+lj2)<1.e-11
        y=x.copy();y[:4]+=[-.002,.001,.00001,.001];y[8:13]=np.arange(5)
        s=jump(h,j,y,frac,quad,physical) if mode=='free' else np.zeros(4)
        assert np.max(abs(s-step))<1.e-10
        y[:4]=x[:4]
        zz,a=project(h,j,y,s,frac,quad,physical)
        assert np.max(abs(zz-y-z+x))<1.e-9
    if not physical:
        o.update(keep=1,out='pass')
        return o
    # Even if all of these survive, the omitted contribution to the
    # unconditioned estimate is bounded by exp(-40).
    if logw<-40. and not verify:
        o.update(out='negligible')
        return o
    state=test(*args,years)
    o.update(out=state['status'],keep=state['keep'],energy=state['de'],angular=state['dl'])
    if verify and state['keep']:
        exact,_,_=data_at(h,j,z,actual,grid(h.d,7),True,3.e-11)
        o['accuracy']=abs(r['delta_log']-exact['delta_log'])
        assert o['accuracy']<.0007
    return o
def run(i,k,ng,n,years,verify,tag,mode):
    it=time.time()
    a,block=divmod(i,ng)
    rep,j=divmod(a,2);j+=1
    h=Setup(k);quad=grid(h.d,3);l,u=window(k)
    f,b=readfit(k,rep,0);assert b['observations']==digest(h.d)
    cdf=np.cumsum(b['w']);cdf[-1]=1.
    rng=qmc.Sobol(8,scramble=True,seed=seed(f'null_{tag}_{k}_{rep}_{j}'))
    if block:rng.fast_forward(block*n)
    data=rng.random(n);output=[]
    for r,y in enumerate(data):
        idx=np.searchsorted(cdf,y[0]);x=b['p'][idx].copy()
        t=13+7*(j-1)
        p=l*(u/l)**y[1];frac=.001*(1./.011)**y[4]
        x[t:t+7]=[p,.6*y[2],y[3],0.,2.*y[5]-1.,T*y[6],T*y[7]]
        m=b['meta'][idx]
        key=dict(tag=tag,mode=mode,case=k,model=j,years=years,rep=rep,block=block,ng=ng,n=n,i=r,index=idx,P=p,
                frac=frac,e=x[t+1],phase=x[t+2],ci=x[t+4],node=x[t+5],peri=x[t+6])
        for phys in [False,True]:
            a=one(h,j,x,m,frac,quad,phys,years,verify,mode)
            output.append(dict(key,law='dynamical' if phys else 'ellipse',**a))
        if verify or (r+1)%32==0:print(r,a['out'],a.get('logw'),a.get('err'),time.time()-it,flush=True)
    if verify:assert any(q['keep'] for q in output if q['law']=='dynamical')
    save(f'fromnull/{tag}_{k}_{j}_{rep}_{block}',output)
if __name__=='__main__':
    _,index,key,ng,n,years,check,tag,mode=sys.argv
    assert mode in ['free','fixed']
    run(int(index),key,int(ng),int(n),int(years),int(check),tag,mode)
