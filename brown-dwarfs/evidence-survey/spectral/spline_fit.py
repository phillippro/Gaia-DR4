"""Joint, template-free relative shifts of CD-35 2722 B.
The data are the first-pass atmosphere-corrected wavelengths and pixels.
No stellar template, literature RV or orbital period is an input. Each detector
segment has its own rest spectrum and correlated RV estimates on a sum-zero gauge.
"""
import os,sys,time,hashlib,csv
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import solveh_banded,helmert
from disjoint import prepare,load,D,save
F=D/'basis'
C=299792.458
def capture(hs):
    d,cal,raw=load()
    F.mkdir(exist_ok=True)
    rows=[]
    for h in hs:
        use=[];spec=[]
        for i,(r,a) in enumerate(zip(d,raw[:,h])):
            if r['snr']<6. or not float(cal[h,i]['shift_se'])<.70:continue
            q=prepare(a,r['bary'],.76)
            if q is None:continue
            x,y,w=q
            # Preserve the original, nonuniform wavelength sampling. Recompute
            # continuum normalization at the chosen cuts in the actual fit.
            good=(w>0)&np.isfinite(w+y)
            for c in (x,y,w):assert np.isfinite(c).all()
            obs=a.copy();obs[3]=good
            use.append(i);spec.append(obs)
        if not use:continue
        n=np.take([a['bary'] for a in d],use)
        err=[float(cal[h,i]['shift_se']) for i in use]
        # Encode log wavelength relative to a nearby arbitrary origin with
        # sub-m/s rounding. Other arrays need only the precision of the input.
        rawpix=np.asarray(spec)
        wl=np.median(rawpix[0,0])
        X=(np.log(rawpix[:,0]/wl)*C).astype(np.float32)
        F1=rawpix[:,1:].astype(np.float32)
        tmp=F/f'pixels_{h:02d}.npz'
        np.savez_compressed(tmp,h=h,ix=use,berv=n,se=err,x=X,wl=wl,data=F1)
        dvel=np.amax(abs(X.astype(float)-np.log(rawpix[:,0]/wl)*C))
        assert dvel<.0002
        rows.append(dict(h=h,n=len(use),wl=wl,emax=dvel,sha=hashlib.sha256(tmp.read_bytes()).hexdigest(),
                    bytes=tmp.stat().st_size))
    save('basis_manifest.csv',rows)
def pixels(h,trans,skip=-1,return_origin=False):
    with np.load(F/f'pixels_{h:02d}.npz') as z:
        ii=z['ix'];e=z['se'];x=z['x'].astype(float);y=z['data'].astype(float)
        lam=z['wl']*np.exp(x/C)
        B=z['berv']
    if skip>0:
        rows=list(csv.DictReader(open(D/'epochs.csv')))
        accept=np.array([int(rows[i]['season'])!=skip for i in ii])
    else:accept=np.ones(len(ii),bool)
    k=[];dat=[]
    for j,i in enumerate(ii):
        if not accept[j]:continue
        d=prepare(np.vstack([lam[j],y[j]]),B[j],trans)
        if d is None:continue
        pos,val,w=d;tr=y[j,3];slope=y[j,4]
        sel=(w>0)&(np.arange(len(w))>=10)&(np.arange(len(w))<len(w)-10)
        if sel.sum()<180:continue
        xx=pos[sel];f=val[sel];weight=w[sel];r=tr[sel];t=slope[sel]
        dat.append(np.column_stack((np.full(len(xx),len(k)),xx,f,weight,2*(xx-np.mean(pos))/np.ptp(pos),1-r,t)))
        k.append(j)
    if len(k)<8:return None
    mat=np.vstack(dat);origin=mat[:,1].min()-15.;mat[:,1]-=origin
    if return_origin:return (ii[k],e[k],mat),origin
    return ii[k],e[k],mat
def operator(x,step,n):
    # Cubic B-spline amplitudes and d/dx on a velocity-spaced grid.
    z=x/step;k=np.floor(z).astype(int);f=z-k;g=1.-f
    assert min(k)>=1 and max(k)+2<n
    i=k[:,None]+np.array([-1,0,1,2])
    b=np.column_stack([g**3,4.-6*f**2+3*f**3,4.-6*g**2+3*g**3,f**3])/6
    v=np.column_stack([-g**2,3*f*f-4*f,4*g-3*g*g,f*f])/(2*step)
    return i,b,v
def mat(i,v,n):
    return sparse.csr_matrix((v.ravel(),i.ravel(),np.arange(0,i.size+1,i.shape[1])),shape=(len(i),n))
def symmetric(A):
    return (A+A.T)*.5
def banded(A,b):
    # A has half bandwidth three. Check the unused diagonals explicitly.
    a=np.zeros((4,A.shape[0]))
    for k in range(4):a[k,:len(a[k])-k]=A.diagonal(-k)
    q=solveh_banded(a,b,lower=True,check_finite=False)
    assert abs(A@q-b).max()<1.e-6*(1+np.max(abs(b)))
    return q
def inverse_hessian(G,U,d,n,l):
    # First eliminate spectrum coefficients, then impose sum(v)=0 exactly.
    T=U.toarray();C=banded(G,T)
    S=symmetric(d.toarray()-T.T@C)
    # Fix the mean spectrum depth. Otherwise a smoothness prior can be
    # satisfied by shrinking the spectrum and increasing all line scales.
    H=helmert(n).T
    B=np.zeros((n+n*l,n+n*l-2));B[:n,:n-1]=H
    B[n::l,n-1:2*n-2]=H
    B[np.setdiff1d(np.arange(n,n+n*l),np.arange(n,n+n*l,l)),2*n-2:]=np.eye(n*(l-1))
    A=symmetric(B.T@S@B)
    cf=np.linalg.cholesky(A)
    inv=np.linalg.solve(cf,B.T)
    return symmetric(inv.T@inv),C
def solve(group,step=1.85,rough=.018,tell=True,inj=None,iterations=21,check=False,training=False):
    dates,se,a=group
    n=len(dates);idx=a[:,0].astype(int)
    X,y,w,t,b,q=a[:,1:].T
    X=X+5.-X.min()%step
    ncoef=int(np.ceil(max(X)/step))+14
    if inj is not None:X=X+inj[dates[idx]]
    Z=np.column_stack([np.ones(len(y)),t,t*t-1./3.,b,q] if tell else [np.ones(len(y)),t,t*t-1./3.])
    sd=np.array([.09,.055,.043,.35,.70] if tell else [.09,.055,.043])
    l=Z.shape[1]+1 # continuum, optional atmospheric residuals and depth
    lin=np.r_[np.zeros(n),np.tile(np.r_[.30,sd]**-2,n)]
    c=np.zeros(ncoef);u=np.zeros(n*(1+l));gauge=helmert(n)
    roughness=sparse.diags([1.,-2.,1.],[0,1,2],shape=(ncoef-2,ncoef),format='csr')
    penalty=(roughness.T@roughness)/rough**2+sparse.eye(ncoef)*1./.25**2
    old=np.inf;down=np.ones_like(y);sample=[]
    for it in range(iterations+1):
        vel=u[:n];p=u[n:].reshape(n,l);amp=1.+p[:,0]
        i,B,V=operator(X-vel[idx],step,ncoef)
        S=mat(i,B*amp[idx,None],ncoef)
        f=np.einsum('ij,ij->i',B,c[i]);dv=-np.einsum('ij,ij->i',V,c[i])*amp[idx]
        res=y-amp[idx]*f-np.einsum('ij,ij->i',Z,p[idx,1:])
        if it>=1:down=1./(1.+w*res**2/16.)
        iv=w*down
        W=S.T.multiply(iv).tocsr();G=(W@S+penalty).tocsr()
        r=W@res-penalty@c
        dc=banded(G,r)
        if it==0:c+=dc;continue
        design=mat(np.column_stack([idx,n+idx[:,None]*l+np.arange(l)]),
                   np.column_stack([dv,f,Z]),len(u))
        U=W@design
        T=design.T.multiply(iv).tocsr()
        L=T@design+sparse.diags(lin)
        inv,C0=inverse_hessian(G,U,L,n,l)
        du=inv@(T@res-lin*u-U.T@dc)
        dc-=C0@du
        obj=np.sum(16.*np.log1p(w*res*res/16.))+u@(lin*u)+c@(penalty@c)
        if check and it==1:
            expect=np.linalg.solve(G.toarray(),U.toarray())
            assert np.max(abs(expect-C0))<1.e-6
        sample.append([obj,max(abs(du[:n])),max(abs(du[n:])),max(abs(dc))])
        if (it>2 and max(abs(du[:n]))<.00010 and max(abs(du[n:]))<.00010) or it==iterations:break
        # Conservative steps for segments with little spectral structure.
        gain=min(1.,.6/max(.01,max(abs(du[:n]))))
        if max(abs(vel+du[:n]*gain))>6.0:return None
        c+=gain*dc;u+=gain*du
        if min(1.+u[n::l])<.12:return None
        old=obj
    assert abs(np.sum(vel))<1.e-6 and abs(np.mean(amp)-1.)<1.e-7
    cov=inv[:n,:n]
    eps=np.max(abs(cov@np.ones(n)))
    assert eps<1.e-7
    err=np.sqrt(cov.diagonal());N=np.bincount(idx)
    scatter=np.sqrt(np.bincount(idx,weights=iv*res**2)/N)
    if training=='profiles':
        last_rhs=T@res-lin*u;last_res=res
    res=dict(n=n,iterations=it,max_dv=sample[-1][1],max_shift=max(abs(vel)),min_amp=min(amp),max_amp=max(amp),
             med_sd=np.median(err),max_sd=max(err),med_resid=np.median(scatter),gauge=eps,rms=np.std(vel),
             pixels=len(idx),ncoef=ncoef,drop=sample[0][0]-sample[-1][0],nonmon=int(np.sum(np.diff(np.array(sample)[:,0])>1e-5)))
    extra=dict(inv=inv,cross=C0,normal=G,hit=S.T@np.ones(len(y))) if training else {}
    if training=='profiles':
        # Conditional Gauss-Newton equations for the line-shape check.
        # Original RV solution, with no extra shape directions fitted yet.
        extra.update(full_design=design,weights=iv,base_map=W,normal_small=L,offdiag=U,
            spectrum_rhs=r,small_rhs=last_rhs,flux_residual=last_res,lin=lin,
            Xstar=X-vel[idx],idx=idx,local_parameters=u.copy())
    return res,dict(**extra,ix=dates,se=se,v=vel,sd=err,cov=cov,amp=amp,count=N,rms=scatter,trace=sample,
                    spectrum=c,step=step,shiftgrid=5.-a[:,1].min()%step)
if __name__=='__main__' and len(sys.argv)>1 and sys.argv[1]=='capture':capture(range(21))

VARIANTS=dict(joint=(.90,1.85,.018,True,-1),tight=(.97,1.85,.018,True,-1),dry=(.80,1.85,.018,True,-1),
     plain=(.90,1.85,.018,False,-1),fine=(.90,1.30,.011,True,-1),wide=(.90,2.55,.027,True,-1),
     leave1=(.90,1.85,.018,True,1),leave2=(.90,1.85,.018,True,2),leave3=(.90,1.85,.018,True,3))
def move(group,result,dv):
    # Preserve actual sky lines, outlier residuals and errors, changing only
    # the modeled stellar flux on the original nonuniform pixel coordinates.
    ii,se,data=group;m=data.copy()
    assert np.all(ii==result['ix'])
    j=data[:,0].astype(int);s=result['spectrum']
    def flux(z):
        i,b,_=operator(z,result['step'],len(s))
        return np.einsum('ij,ij->i',s[i],b)*result['amp'][j]
    x=data[:,1]+result['shiftgrid']-result['v'][j]
    m[:,2]+=flux(x-dv[ii[j]])-flux(x)
    return ii,se,m
def orbitblind(h,test):
    start=time.time()
    path=F/f'pixels_{h:02d}.npz'
    match=next(r for r in csv.DictReader(open(D/'basis_manifest.csv')) if int(r['h'])==h)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==match['sha']
    rng=np.random.default_rng(676901+h)
    offsets=np.random.default_rng(676901).normal(0.,.35,23)
    summary=[];measure=[];verification=[]
    for label,(trans,dx,rough,atm,skip) in VARIANTS.items():
        if test and label not in ('joint','fine','leave1'):continue
        a=pixels(h,trans,skip)
        r=dict(h=h,label=label,cut=trans,dx=dx,penalty=rough,atmosphere=atm,excluded=skip)
        val=solve(a,dx,rough,atm,check=(test and label=='joint')) if a is not None else None
        if val is None:summary.append(dict(r,accepted=False,reason='unconstrained'));continue
        key,g=val;s=g['ix'];model=g['v']
        good=key['max_dv']<.01 and key['max_sd']<2. and key['min_amp']>.35 and key['max_amp']<1.8
        r.update(key,accepted=good,reason='ok' if good else 'quality')
        summary.append(r)
        if not good:continue
        if label=='joint':
            # A change in wavelength coordinates tests translation equivariance.
            # For the second injection shift stellar features only. The input
            # spectrum here has a different basis from the estimator.
            second=solve(a,1.45,.013,True)
            v1=solve(a,dx,rough,atm,inj=offsets)
            v2=solve(move(a,second[1],offsets),dx,rough,atm) if second is not None else None
            for mode,case in [('coord',v1),('flux',v2)]:
                if case is None:continue
                d=case[1]['v']-model
                w=offsets[s]-offsets[s].mean();err=d-w
                r[mode+'_gain']=(d@w)/(w@w)
                r[mode+'_std']=np.std(err)
                r[mode+'_max']=max(abs(err))
                for j,ix in enumerate(s):
                    verification.append(dict(h=h,method=mode,ix=ix,amount=w[j],recovered=d[j],error=err[j]))
            if test:
                assert abs(r['coord_gain']-1.)<.005 and abs(r['flux_gain']-1.)<.20,r
        for j,ix in enumerate(s):
            m=dict(h=h,label=label,ix=ix,shift=g['v'][j],shift_err=g['sd'][j],cal_se=g['se'][j],
                   depth=g['amp'][j],pixels=g['count'][j],weighted_rms=g['rms'][j])
            m.update({'c%02d'%k:g['cov'][j,i] for i,k in enumerate(s)})
            measure.append(m)
        print(h,label,round(key['max_dv'],7),round(key['med_sd'],3),round(time.time()-start,2),flush=True)
    stem=('test' if test else 'prod')+'_%02d'%h
    save('basis/status_'+stem+'.csv',summary)
    if measure:save('basis/rv_'+stem+'.csv',measure)
    if verification:save('basis/inject_'+stem+'.csv',verification)
if __name__=='__main__' and len(sys.argv)>1 and sys.argv[1]!='capture':
    orbitblind(int(sys.argv[1]),len(sys.argv)>2)

