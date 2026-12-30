"""Common apparent orbit, direct integration from one no-extra-body fit.

The same orbit is visible in B minus A under both locations. Only the
absolute velocities, absolute astrometry, other relative positions and
resolved spectra can discriminate. For a sharply truncated velocity
likelihood sample close to both poles as well as isotropic orientations.
Do not condition either host on a high-dimensional alternative fit.
"""
import os
os.environ['BD_LOCATION']='1'
from moon_cells import *
from rv_cubature import Noise,verify_noise
from map_transport import logwidth
import hashlib,time
lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
lib.set_intersection.argtypes=lib.link_motion.argtypes=[ptr,ct.c_int]
lib.set_intersection.restype=lib.link_motion.restype=None
def motion(m,mask):lib.link_motion(m.ptr,mask)
intervals={'full':(10.,1000.),'long':(470.,540.),'exact':(277.59,277.59),
           'short':(260.,300.),'mid':(60.,130.),'late':(400.,650.)}
phys={'track':(.001,.1),'common':(.001,.10),'long':(.001,.10)}
binned={'q1':(.001,.003),'q2':(.003,.006),'q3':(.006,.012),
        'qall':(.001,.026),'focus':(.012,.026)}
def windows(window):
    if window=='full':return dict(track=phys['track'],common=phys['common'],fixed=binned['focus'])
    if window=='long':return dict(long=phys['long'],**binned)
    if window=='exact':return {'exact':binned['focus']}
    return {window:phys['track'],window+'q4':binned['focus']}
def angular_prior(u,eps,defense):
    z=2.*u[:,3]-1.
    tau=np.log1p(1./eps)
    y=np.where(u[:,8]<defense,1.-abs(z),eps*np.expm1(tau*(1.-abs(z))))
    ci=np.sign(z)*(1.-y)
    inv=1./(defense+(1.-defense)/(tau*(y+eps)))
    return ci,np.log(inv)
def report(base,name,posterior,idx,p,q,e,ci,L,mb):
    N=len(p)
    out=[]
    for method,lw in posterior.items():
        norm=logsumexp(lw)
        if not np.isfinite(norm):continue
        pw=np.exp(lw-norm);par=np.bincount(idx,weights=pw)
        sec=logsumexp(lw.reshape(16,-1),axis=1)-np.log(N/16)
        avg=norm-np.log(N);i=pw.argmax()
        row=dict(base,window=name,method=method,ell=avg,BF=np.exp(avg),n_good=np.isfinite(lw).sum(),
             ess=ess(pw),peak=pw.max(),parent_ess=ess(par),parent_peak=par.max(),
             max_block=np.max(np.exp(sec-avg))/16.,med_block=np.median(np.exp(sec-avg))/16.,
             best_e=e[i],best_p=p[i],best_q=q[i],best_mass_A=q[i]*L[i],best_mass_B=q[i]*mb[i],
             incl_pole=np.degrees(np.arccos(min(1.,abs(ci[i])))),
             frac13=pw@(q*L>13.),pole3=pw@(abs(ci)>np.cos(np.radians(3.))),
             pole10=pw@(abs(ci)>np.cos(np.radians(10.))),high_e=pw@(e>.6))
        out.append(row)
    return out
def subset(window,name,a,b,P,Q,E,M,known):
    # Normalize log-mass and log-period support at the *target* state.
    # Fixed-fraction windows need no stellar mass cut, as in field_location.
    ma,mb=M[:,4:6].T
    L=np.cbrt((ma*MJ)**2*mb)
    if name in phys or name in intervals and name!='exact':
        a=np.maximum(a,.03/L);b=np.minimum(b,13./L)
    t=(Q>=a)&(Q<b)
    if window=='exact':
        # q is sampled directly over this interval in the fixed-P test.
        assert np.all(t)
        return np.zeros(len(Q))
    v=np.broadcast_to(np.log(np.log(100.)/np.log(b/a)),(len(P),)).copy()
    if name=='common':
        w=np.minimum(logwidth(M,E,False,known),logwidth(M,E,True,known))
        t&=(w>0.)&(np.log(P/10.)<=w)
        v[t]+=np.log(np.log(100.)/w[t])
    return np.where(t,v,-np.inf)
def evaluate(m,plan,U,X,choice,noise,fine,t,extra,first):
    n=m.nw
    Z=plan.z+plan.w*U[:,n:n+7]
    shifts=plan.plan(U,first)
    Y=X+shifts[choice,np.arange(len(X))]
    den=logsumexp(np.stack([plan.raw(Y-d) for d in shifts])+np.log(plan.mix[:,None]),axis=0)
    assert np.isfinite(den).all()
    if first:
        native=np.stack([plan.raw(Y-d) for d in shifts])[choice,np.arange(len(X))]
        np.testing.assert_allclose(native,plan.raw(X),atol=1.e-6,rtol=1.e-9)
    L0,M0=m.batch(Y,'')
    live=L0>-1.e90
    assert live.any()
    X0=Y[live];Z=Z[live];M0=M0[live]
    L=np.cbrt((M0[:,4]*MJ)**2*M0[:,5])
    B=insert(X0,Z,0,n)
    A=B.copy();A[:,n+1]+=np.log(L)
    motion(m,0)
    score,b=m.batch(B,'B')
    fit,a=m.batch(A,'A')
    assert (score>-1.e90).all() and (fit>-1.e90).all()
    # Source offset priors and the sky likelihood are evaluated at the
    # translated point. Both hosts imply exactly the same B-A component.
    g=score-den[live]-.5*np.sum(X0[:,plan.o:]**2,axis=1)
    diag=np.zeros(5)
    np.testing.assert_allclose(b[:,20],a[:,20],atol=1.e-7)
    np.testing.assert_allclose(b[:,10],a[:,10],atol=1.e-8)
    np.testing.assert_allclose(b[:,[15,16,18,19]],M0[:,[15,16,18,19]],atol=1.e-6)
    co=-.5*((a-b)[:,14]+(a-b)[:,17])
    ast=-.5*((a-b)[:,15]+(a-b)[:,18])
    rv=-.5*((a-b)[:,16]+(a-b)[:,19])
    np.testing.assert_allclose(fit-score,co+ast+rv,atol=1.e-6)
    if not m.known:assert np.max(abs(co))<1.e-6
    # Conditional on target sky variables, change the jitter density
    # from its old conditional to the new one using the integrated RV
    # ratio. Neither its old value nor a second RV term enters this ratio.
    T=m.d['tr']
    y0=m.d['yr'][None,:]-predict(m,X0,'',T)[1][:,:,2]
    y1=y0+additional(T-m.ref,A[:,n:n+7],M0[:,4],M0[:,7],True)[:,:,2]
    raw=noise.calc(y1)[:,0]-noise.calc(y0)[:,0]
    # Separate the two absolute-astrometry channels. The uncertainty in
    # their common zero point is retained, so the contributions need not add.
    ds={}
    for bit in (1,2):
        motion(m,bit)
        o,h=m.batch(B,'B')
        ds[bit]=o-score
    motion(m,0)
    ans={'B':g,'plus_c':g+co,'plus_Gaia':g+ds[1],'plus_Hip':g+ds[2],
         'plus_scan':g+ast,'plus_RV':g+raw,'plus_scan_c':g+co+ast,
         'plus_RV_c':g+co+raw,'A':g+co+ast+raw,'A_raw':g+co+ast+rv}
    if first:
        motion(m,15)
        mat=m.batch(B,'B')[0]
        diag[0]=np.max(abs(mat-fit))
        motion(m,0)
        np.testing.assert_allclose(mat,fit,atol=1.e-6,rtol=1.e-10)
        for i in np.arange(min(len(A),8)):
            diag[1]=max(diag[1],verify_noise(m,X0[i],y0[i],M0[i],n),verify_noise(m,A[i],y1[i],a[i],n+7))
            ya=m.predict(A[i,:n+7],'A')[0]
            yb=m.predict(B[i,:n+7],'B')[0]
            diag[2]=max(diag[2],np.max(abs(ya[m.rcol]+y1[i]-m.d['yr'])),
                np.max(abs((ya[m.icol]-yb[m.icol]).reshape(-1,2)[np.array(m.d['bb'],bool)])))
    best=np.argsort(ans['A'])[-min(6,len(A)):]
    worst=np.argsort(ans['plus_RV'])[-min(3,len(A)):]
    sel=np.unique(np.r_[best,worst])
    diff=(fine.calc(y1[sel])[:,0]-fine.calc(y0[sel])[:,0])-raw[sel]
    diag[3]=np.max(abs(diff))
    if len(t):
        for x,j,name in ((B,2,'B'),(A,1,'A')):
            # This check uses the joint velocity-noise samples. The Gaia
            # RVS estimate of the systemic velocity depends on those draws.
            ev,err=reduced(m.k,len(x),t,extra,fc.sky(m,x,j,t),first)
            diag[4]=max(diag[4],err)
            for c,y in ev.items():
                if c!='sky':ans[name+'@'+c]=ans['A_raw' if j==1 else 'B']+y
    assert max(diag[:3])<1.e-5
    return live,ans,M0,diag

def one(token,r,tag,window,k,law,epsilon,defense,red,nj,rep,alternative=None):
    tic=time.time();N=2**k
    key,case=token.split('.')
    if alternative is None:m,g=loadmodel(key,case,r)
    else:m,g=alternative
    n=m.nw
    lib.set_hill(m.ptr,0.)
    motion(m,0);lib.set_intersection(m.ptr,0)
    p,a=list(list_results(m.k,0,[g]))[r]
    if alternative is None:assert int(a['task'])==5*r
    seed=int.from_bytes(hashlib.sha256(repr(('mloc5',token,tag,window,k,r,rep)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    with np.load(p) as F:
        X,U,M=F['x'],F['u'],F['meta']
        idx=resamp(probability(F['lw']),N,rng)
        plan=Shift(m,'',F['chart'],a['scale'],law)
    print(token,r,rep,tag,seed,window,N,m.nr,flush=True)
    noise=Noise(m.d,m.k,red,nj,custom=False)
    fine=Noise(m.d,m.k,red*2,nj*2,custom=False)
    t,extra=fc.info(m.k)
    if len(t):
        ids,iv=np.unique(idx,return_inverse=True)
        ev,err=reduced(m.k,len(ids),t,extra,fc.sky(m,X[ids],0,t),True)
        low={c:logsumexp(v[iv])-np.log(N) for c,v in ev.items()}
        assert err<.001
    grid=qmc.Sobol(9,scramble=True,seed=rng).random_base2(k)
    grid[:,3],ri=angular_prior(grid,epsilon,defense)
    grid[:,3]=.5*(1.+grid[:,3])
    lo,hi=intervals[window]
    grid[:,0]=(np.log(lo/10.)+np.log(hi/lo)*grid[:,0])/np.log(100.)
    if window=='exact':
        l,h=binned['focus']
        grid[:,1]=(np.log(l/.001)+np.log(h/l)*grid[:,1])/np.log(100.)
    # Verify the sampled measure, including the pole transformation.
    Z=plan.z+plan.w*grid[:,:7]
    P,Q=np.exp(Z[:,:2]).T;E,C=Z[:,2:4].T
    assert min(P)>lo-1.e-8 and max(P)<hi+1.e-8 and np.max(abs(C))<=1.
    assert abs(np.exp(ri).mean()-1.)<.02
    choices=np.searchsorted(np.cumsum(plan.mix),grid[:,7])
    wd=windows(window);fields={};admit={v:np.full(N,-np.inf) for v in wd}
    B=M[idx,5].copy();L=np.cbrt((M[idx,4]*MJ)**2*B)
    check=[]
    for i in range(0,N,512):
        s=slice(i,i+512)
        ix=idx[s]
        live,d,mx,c=evaluate(m,plan,insert(U[ix],grid[s,:7],0,n),X[ix],choices[s],
                          noise,fine,t,extra,i==0)
        check.append(c)
        v=i+np.flatnonzero(live)
        B[v]=mx[:,5];L[v]=np.cbrt((mx[:,4]*MJ)**2*B[v])
        for h1,q in d.items():
            if h1 not in fields:fields[h1]=np.full(N,-np.inf)
            fields[h1][v]=q+ri[v]-(low[h1.split('@')[1]] if '@' in h1 else 0.)
        for name,(l,h) in wd.items():
            admit[name][v]=subset(window,name,l,h,P[v],Q[v],E[v],mx,m.known)
        if (i+512)%32768==0:print(i+512,time.time()-tic,flush=True)
    check=np.asarray(check);top=check.max(axis=0)
    head=dict(key=key,case=case,hd=m.k,tag=tag,seed=seed,source=a['seed'],rep=rep,r=r,n=N,
              interval=window,scheme=law,eps=epsilon,defense=defense,nr=red,nj=nj,rate=np.exp(ri).mean(),
              match=top[0],noise=top[1],sky=top[2],quad=top[3],vel=top[4],seconds=time.time()-tic)
    rows=[]
    for name,w in admit.items():
        rows.extend(report(head,name,{s:v+w for s,v in fields.items()},idx,P,Q,E,C,L,B))
    root=O/'matched';root.mkdir(exist_ok=True,parents=True)
    suffix='_'.join([key,case,tag,window,str(rep)])
    if alternative is None:
        np.savez_compressed(root/(suffix+'.npz'),**fields,P=P,q=Q,e=E,ci=C,L=L,mb=B,idx=idx,choice=choices,
                            **{'add_'+s:v for s,v in admit.items()})
    write(('mtloc_' if alternative is None else 'compress_marg_')+suffix,rows)
    print('done',head,flush=True)
    for t in rows:
        if t['method'] in ('B','A','A_raw','plus_RV','plus_scan'):
            print(t['window'],t['method'],t['BF'],t['parent_ess'],t['parent_peak'],flush=True)
if __name__=='__main__':
    _,targets,window,tag,k,law,eps,defense,nr,nj,off=sys.argv
    targets=targets.split(',');rep,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(targets))
    rep+=int(off)
    one(targets[i],rep%3,tag,window,int(k),law,float(eps),float(defense),int(nr),int(nj),rep)
