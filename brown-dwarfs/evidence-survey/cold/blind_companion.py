"""Blind localization test using the absolute B time series.

Fit four projected circular coefficients on B over a fixed frequency bank.
Compare (1) holding out *all* primary data, (2) the angular + Doppler
experiment with the same derivative of the known stellar orbit, (3) six
unrestricted sine/cosine coefficients on the star at each frequency, four
in the sky and two in velocity. The third test is a deliberately broader
nuisance model than a circular stellar planet. All are Gaussian diagnostics
conditional on a posterior sky/orbit and noise realization. Re-estimate
the linear nuisance directions for every trial and injection.
"""
from contrast_centered import *
from scipy.stats import chi2
from scipy.linalg import svd
def project(h,d,z,x,ref,jit):
    h.model=int(x is not None);h.u[14:28]=z[2:16]
    D,y,C=h.design(np.log(z[:2]/.006)/9.)
    w=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    P=np.eye(h.extra,D.shape[1])
    A=np.vstack((w@D,P)); yy=np.r_[w@y,np.zeros(h.extra)]
    S=np.vstack((w[:,:h.ng],np.zeros((h.extra,h.ng))))
    W,_=basis(A)
    qr=abs(np.linalg.norm(W@yy)**2-ref[2])
    assert qr<2.e-5,qr
    R=block_diag(*[solve_triangular(np.linalg.cholesky(g.C+j*j*g.R),np.eye(g.n),lower=True)for g,j in zip(d.groups,jit)])
    L=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
    rv0=d.v if x is None else d.v-vf.rv(d.t,x[None,:])[0]
    astro,rv,err=derivatives(h,d,x,z,ref[1])
    H=np.c_[block_diag(A,R@L),np.vstack((S@astro,R@rv))]
    W,rank=basis(H)
    joint=W@block_diag(S,R)
    u=W@np.r_[yy,R@rv0]
    # Separate analysis with no information on A. Independent position,
    # proper motion, parallax and colour, plus B's own curvature prior.
    # A's position / perspective does not constrain B's proper motion.
    t,e,n,_,_,pf,c,b,m,_,_=h.data.T
    ids=np.flatnonzero(b==1.)
    J=np.c_[e,n,e*t*m/Y,n*t*m/Y,pf*m,c][ids]
    V=np.c_[e,n][ids]*(t[ids,None]/Y)**2*.5
    Cb=C[np.ix_(ids,ids)]+(V@V.T)*h.meta[6]**2
    # Additional Gaussian columns (including a parallax difference)
    # are marginalized exactly. Their components in J project to zero.
    E=D[ids,:h.extra]
    Cb+=E@E.T
    vb=solve_triangular(np.linalg.cholesky(Cb),np.eye(len(ids)),lower=True)
    WW,rb=basis(vb@J)
    assert rb==6 and WW.shape[0]>4
    solo=np.zeros((len(WW),joint.shape[1]))
    solo[:,ids]=WW@vb
    ysolo=solo[:,ids]@y[ids]
    Aids=np.flatnonzero(b==0.)
    assert len(ids)+len(Aids)==h.ng
    assert np.max(abs(solo[:,np.r_[Aids,np.arange(h.ng,h.ng+d.n)]]))==0.
    # A random linear response in whitened space has finite support on
    # the column span of B's actual visits. Compress only roundoff nulls.
    Z=joint[:,ids]
    V,sv,_=np.linalg.svd(Z,full_matrices=False)
    V=V[:,sv>sv.max()*1.e-12]
    tol=np.max(abs(Z-V@(V.T@Z)))/(1.+np.max(abs(Z)))
    assert tol<1.e-9 and len(ids)>=V.shape[1]>4
    cal=dict(jitterA=z[0],jitterB=z[1],plx=ref[1],nA=len(Aids)-(h.ng-h.nGaia),nB=len(ids),nHip=h.ng-h.nGaia,
           nrv=d.n,qr=qr,derivative=err,compression=tol,rank0=rank)
    return dict(solo=(solo,ysolo),joint=(V.T@joint,V.T@u),freeA=(joint,u)),ids,Aids,cal
def plane(F,t,u,v):
    phase=T*F[:,None]*t[None,:]
    c=np.cos(phase);s=np.sin(phase)
    return np.stack([c*u,s*u,c*v,s*v],axis=2)
def matrices(h,d,Z,F,indices,isfree):
    b,a=indices
    t,e,n,_,_,_,_,_,g,_,_=h.data.T
    t=t*(1.-vf.LB) # frequencies in TDB days
    B=Z[:,b]@plane(F,t[b],e[b]*g[b],n[b]*g[b])
    if not isfree:return B,None
    U=Z[:,a]@plane(F,t[a],e[a]*g[a],n[a]*g[a])
    r=T*F[:,None]*(d.t-vf.tdb(ll.JD))[None,:]
    W=np.sinc(F[:,None]*d.exposure)
    rv=Z[:,h.ng:]@np.stack([W*np.cos(r),W*np.sin(r)],axis=2)
    return B,np.concatenate([U,rv],axis=2)
def gram(B):
    X=B/np.linalg.norm(B,axis=1)[:,None,:]
    L=np.linalg.cholesky(X.transpose(0,2,1)@X)
    return X@np.linalg.inv(L.transpose(0,2,1))
def bank(h,d,Z,F,idx,isfree):
    n=len(F)
    out=np.empty((n,4,len(Z)),np.float32)
    err=0.;corr=0.
    for j in range(0,n,100):
        sl=slice(j,j+100)
        B,A=matrices(h,d,Z,F[sl],idx,isfree)
        if A is not None:
            V=gram(A)
            B=B-V@(V.transpose(0,2,1)@B)
        G=gram(B)
        out[sl]=G.transpose(0,2,1)
        q=out[sl].astype(float)
        err=max(err,np.max(abs(q@q.transpose(0,2,1)-np.eye(4))))
        if isfree:corr=max(corr,np.max(abs(q@V)))
    assert max(err,corr)<5.e-6,(err,corr)
    return out.reshape(-1,len(Z)),err,corr
def peak(x,band):
    ids=np.arange(len(x))
    ind=np.argmax(x[:,band],axis=1)+band.start
    return x[ids,ind],ind
def search(M,Y,grid):
    a=np.asarray(Y,dtype=np.float32)
    out=[]
    for j in range(0,len(Y),168):
        X=(a[j:j+168]@M.T).reshape(len(a[j:j+168]),-1,4)
        chi=np.einsum('ijk,ijk->ij',X,X)
        out.append(np.stack([np.array(peak(chi,q))for q in grid]))
    return np.concatenate(out,axis=2)
def qr_validate(h,d,Z,Y,F,idx,isfree,ind,values):
    # Raw columns and direct refit at independently chosen maxima.
    z=0.
    for i in [0,1,4,len(Y)//2,len(Y)-1]:
        B,A=matrices(h,d,Z,F[int(ind[i]):int(ind[i])+1],idx,isfree)
        rhs=Y[i]
        def improvement(m):
            Q=np.linalg.qr(m)[0];return np.linalg.norm(Q.T@rhs)**2
        if isfree:
            est=improvement(np.c_[A[0],B[0]])-improvement(A[0])
        else:est=improvement(B[0])
        z=max(z,abs(est-values[i])/(1.+abs(est)))
    assert z<2.e-5,z
    return z
def frequencies(span,oversample,low):
    a=1./300.;b=1./10.;c=2.
    def grid(lo,hi):return np.linspace(lo,hi,1+int(np.ceil((hi-lo)*span*oversample)))
    x=grid(a,b)
    if low:return x,[(10.,300.,slice(0,len(x)))]
    f=np.r_[x,grid(b,c)[1:]]
    return f,[(.5,300.,slice(0,len(f))),(10.,300.,slice(0,len(x))),(.5,40.,slice(int(np.searchsorted(f,1./40.)),len(f)))]

def signals(h,d,z,x,m,ms,ref,jit,B,rg,power):
    count=1<<power
    labels=[];vectors=[]
    for lo,hi in [(.5,10.),(10.,40.),(40.,100.),(100.,300.)]:
        u=qmc.Sobol(6,seed=rg.integers(1,2**31).item()).random_base2(power)
        for mass in [.3,1.,3.,5.,13.]:
            a,b,r,par,err,evel=mock(h,d,z,x,m,ms,ref,jit,B,u,mass,lo,hi)
            def add(label,M,y,alpha):
                v=dict(source=label,lo=lo,hi=hi,mass=M,alpha=np.median(alpha),e=par['e'].mean(),both=par['both'].mean(),
                       speed=np.median(par['K']),err=err,vel=evel)
                labels.append((v,par['P']))
                vectors.append(y)
            Y=np.c_[b,np.zeros_like(r)]
            add('B',mass,Y,par['alpha'])
            if mass==1.:
                add('A',mass,np.c_[a,r*rg.choice([-1.,1.],count)[:,None]],par['alpha'])
                # Bright control to verify response at each cadence.
                add('B_mas',0.,Y*(3./par['alpha'])[:,None],np.full(count,3.))
    return labels,vectors
def run(key,case,frame,folder,rep,power,bpow,oversample):
    start=monotonic();seed=vf.nums(f'blindB_{key}_{case}_{frame}_{folder}_{rep}')
    rg=np.random.default_rng(seed)
    h,d,z,x,m,ms,ref,jit,MB=model(key,case,frame,rep,rg)
    proj,b,a,meta=project(h,d,z,x,ref,jit)
    labels,vectors=signals(h,d,z,x,m,ms,ref,jit,MB,rg,power)
    n=1<<power;n0=1<<bpow
    span=np.ptp(h.data[b,0])*(1.-vf.LB)
    full=np.ptp(np.r_[h.data[:,0]*(1.-vf.LB),d.t-vf.tdb(ll.JD)])
    assert full>=span
    head=dict(key=key,rv=case,frame=frame,rep=rep,seed=seed,span=span,full=full,MB=MB,ms=ms,nnoise=n0,n=n,over=oversample,**meta)
    trials=[];fits=[];nulls={}
    idx=b,a
    for mode,(Z,y)in proj.items():
        isfree=mode=='freeA'
        F,bands=frequencies(full if isfree else span,oversample,isfree)
        M,orth,corr=bank(h,d,Z,F,idx,isfree)
        vals=[(s,x)for s,x in zip(labels,vectors)if not isfree or s[0]['lo']>=10.]
        bg=rg.normal(size=(n0,len(y)))
        noise=rg.normal(size=(len(vals)*n,len(y)))
        injected=np.vstack([raw for _,raw in vals])@Z.T
        Y=np.vstack((y,bg,noise+injected))
        if mode=='solo':
            for j,((meta,_),_)in enumerate(vals):
                if meta['source']=='A':assert np.count_nonzero(injected[j*n:(j+1)*n])==0
        results=search(M,Y,[q[2]for q in bands])
        del M
        df=len(y)
        length=np.sum(Y*Y,axis=1)/df
        for (lo,hi,sl),(value,ind)in zip(bands,results):
            peakf=F[ind.astype(int)]
            direct=qr_validate(h,d,Z,Y,F,idx,isfree,ind,value)
            label='{}_{}_{}'.format(mode,lo,hi)
            check0=value[1:1+n0]
            check1=(value/length)[1:1+n0]
            nulls[label]=check0;nulls[label+'_unit']=check1
            c1,c5=np.quantile(check0,[.99,.95],method='higher')
            def rank(s,ref):return (1.+sum(ref>=s))/(len(ref)+1.)
            info=dict(**head,mode=mode,bandlo=lo,bandhi=hi,nfreq=sl.stop-sl.start,df=df,rchi=length[0],orth=orth,correlation=corr,
                   direct=direct,period=1./peakf[0],peak=value[0],fixed=chi2.sf(value[0],4),critical=c1,critical05=c5,
                   tail=rank(value[0],check0),unit_tail=rank(value[0]/length[0],check1))
            fits.append(info)
            for j,((lab,P),_)in enumerate(vals):
                if lab['lo']<lo or lab['hi']>hi:continue
                sec=slice(1+n0+n*j,1+n0+n*(j+1))
                old=slice(n*j,n*(j+1));dy=injected[old]
                height=value[sec];clock=abs(peakf[sec]-1./P)*span<1.
                score=np.linalg.norm(dy,axis=1)
                trials.append(dict(**info,**lab,snr50=np.median(score),oracle=np.mean(ndtr(score-KALPHA)),
                         any01=np.mean(height>c1),recovered01=np.mean((height>c1)&clock),frequency=np.mean(clock),
                         any05=np.mean(height>c5),recovered05=np.mean((height>c5)&clock)))
        print(key,case,frame,rep,mode,df,len(F),fits[-1]['tail'],monotonic()-start,flush=True)
    out=vf.OUT/folder;out.mkdir(exist_ok=True,parents=True)
    globaldir=vf.STORE/folder;globaldir.mkdir(exist_ok=True,parents=True)
    name=f'{key}_{case}_{frame}_{rep}'
    np.savez_compressed(globaldir/(name+'.npz'),**nulls)
    vf.save(out/('fit_'+name+'.csv'),fits)
    vf.save(out/('inject_'+name+'.csv'),trials)
if __name__=='__main__':
    dest,config,power,null,over=sys.argv[1:6];cases=config.split(',')
    index=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));rep,j=divmod(index,len(cases))
    k,r,f=cases[j].split('/')
    run(k,r,f,dest,rep,int(power),int(null),int(over))
