"""External (BT-Settl CIFIST) line shapes. No spectrum of the target is
used for the template. Let velocities, mean broadening and mean asymmetry
float independently for every detector segment. Also inject shifts of a
template at a different temperature to measure calibration sensitivity.
"""
from profile_merge import *
from line_scales import bt,model
from synthetic import tpl
from scipy.linalg import block_diag
from scipy.stats import chi2
def individual(h,ix,se,S,s,T2):
    r=model(S,s)
    if not r:return
    v,f,d,u,X,iv,res,q,var,amp,sc=r
    # Eliminate the full continuum, atmospheric and line-depth model.
    B=np.column_stack([d]+list(kernels(lambda t:amp*S(v+t),5.)))
    W=X.T*iv
    U=B-X@np.linalg.solve(W@X,W@B)
    G=U.T*iv;J=G@U
    if np.linalg.cond(J)>1.e6:return
    L=np.linalg.solve(J,G)
    assert abs(L@B-np.eye(3)).max()<.00001
    m=np.array([u,0.,0.])+L@res
    sigma=sc*np.linalg.inv(J)
    other=-amp*T2(v,1)
    if not np.isfinite(other).all():return
    c=L@other
    key=dict(h=h,ix=ix,se=se,doppler=u,var=sc*var,
          odd_leak=q@B[:,2],velocity_response=q@other,alt_lost=c[0],alt_odd=c[2],scale=sc,amp=amp)
    return key,m,sigma,c
def synthetic(label,temp,cut):
    cache=[];test=[];stats=[];q=tpl(1700 if temp>=1800 else 1800)
    for h in eligible():
        items=[]
        for ix,se,S,s,fold in bt(h,cut,temp):
            r=individual(h,ix,se,S,s,q)
            if r is not None:items.append(r)
        if len(items)<7:continue
        cache.extend(items)
        stats.append(dict(h=h,n=len(items)))
    led,m,S,c=zip(*cache)
    T=np.unique(bg.col(led,'ix')).astype(int)
    assert len(T)==22 and np.array_equal(T,np.load(H/'fit_standard.npz')['T'])
    Q=helmert(len(T));u=len(Q)
    n=len(led)
    ix=bg.col(led,'ix').astype(int);h=bg.col(led,'h').astype(int);se=bg.col(led,'se')
    ref=bg.groups(h);ph=ref.shape[1]
    G=np.eye(len(T))[np.searchsorted(T,ix)]@Q.T
    base=np.column_stack([G,ref]);nc=u+ph
    val=bg.col(led,'doppler')
    physical=np.asarray(m).ravel()
    Vcal=np.diag((se*.55)**2)
    for sd,j in [(.060,3*ix+h%3),(.045,7*ix+h//3)]:
        M=sd*bg.groups(j)
        Vcal+=M@M.T
    output={}
    for key in ['flat','wide']:
        if key=='flat':
            design=base
            covariance=Vcal+np.diag(bg.col(led,'var'))
            obs=val
            alt=G*bg.col(led,'velocity_response')[:,None]
            idx=np.arange(nc);nf=u
        else:
            design=np.kron(base,np.eye(3))
            covariance=block_diag(*S)
            covariance[::3,::3]+=Vcal
            obs=physical
            alt=(np.asarray(c)[:,:,None]*G[:,None,:]).reshape(3*n,u)
            idx=np.arange(3*nc).reshape(nc,3).T
            idx=np.r_[idx[:,:u].ravel(),idx[:,u:].ravel()]
            nf=3*u
        L=design[:,idx].T@inverse(covariance)
        P=symmetric(L@design[:,idx])
        S0=P[:nf,nf:]@inverse(P[nf:,nf:])
        A=L[:nf]-S0@L[nf:]
        J=symmetric(P[:nf,:nf]-S0@P[nf:,:nf])
        b=A@obs;M=J.copy()
        if key=='wide':M[u:,u:]+=np.eye(2*u)/.75**2
        C=inverse(M);x=C@b
        raw=inverse(J)@b
        r=obs-design[:,idx]@np.linalg.solve(P,L@obs)
        test=r@np.linalg.solve(covariance,r)
        assert np.max(abs(C@A@design[:,idx[:u]]-np.eye(nf,u)))<1.e-6
        # Uniform segment zero points, including shape constants, have
        # zero effect after normalization of the nightly contrasts.
        assert abs(A@design[:,idx[nf:]]).max()<1.e-6
        y=x.reshape(-1,u)@Q
        real=raw.reshape(-1,u)@Q
        alt_map=C@A@alt
        variances=Q.T@C[:u,:u]@Q
        t=bg.col([bg.read(D/'epochs.csv')[i] for i in T],'bjd')
        np.savez_compressed(H/f'fit_{label}_{key}.npz',T=T,Q=Q,v=x,C=C,time=t,vel=y[0]*1000.,cols=[] if nf==u else [5,6],
            cov=(variances+np.mean(np.diag(C[:u,:u]))/len(T))*1.e6,M=M,b=b,real=J,sd=.75)
        extra={}
        if key=='wide':
            # Significance of a free profile in a saturated RV model.
            U=J[u:,:u]@inverse(J[:u,:u])
            precision=symmetric(J[u:,u:]-U@J[:u,u:])
            x1=J[2*u:,:2*u]@inverse(J[:2*u,:2*u])
            odd_J=symmetric(J[2*u:,2*u:]-x1@J[:2*u,2*u:])
            hshape=raw[u:]@precision@raw[u:]
            hodd=raw[2*u:]@odd_J@raw[2*u:]
            ln_impr=.5*(x[u:]@precision@raw[u:]-np.linalg.slogdet(np.eye(2*u)+.75**2*precision)[1])
            extra.update(shape_chi=hshape,odd_chi=hodd,ln_shape=ln_impr,odd_p=chi2.sf(hodd,u),
              sd_odd=np.median(np.sqrt(np.diag(inverse(odd_J)))),alt_odd_gain=np.trace(alt_map[2*u:])/u)
        output[key]=(dict(template=temp,cut=cut,name=label,case=key,segments=ph,n=n,chi=test,dof=len(r)-len(idx),
                    reduced=test/(len(r)-len(idx)),other_rv_gain=np.trace(alt_map[:u])/u,
                    med_rv_sd=np.median(np.sqrt(np.diag(variances))),
                    **extra),y,real)
    r=output['flat'][1][0];a=output['wide'][1];v=output['wide'][2]
    d=output['wide'][0];z=np.load(H/'fit_d50_s075.npz')
    O=(z['v'].reshape(3,-1)@z['Q'])[2];ref=np.load(H/'fit_standard.npz')['vel']
    p=lambda x,y:np.corrcoef(x,y)[0,1]
    d.update(raw_odd_sig=np.std(v[2]),measured_odd_sig=np.std(a[2]),corr_shift=p(r,ref),
             corr_odd=p(a[2],O),corr_odd_raw=p(v[2],O),corr_vel_odd=p(r,a[2]),corr_ref_odd=p(ref,a[2]),
             corr_new_odd=p(r,O),median_leak=np.median(bg.col(led,'odd_leak')))
    rows=[]
    for j,k in enumerate(T):
        rows.append(dict(name=label,ix=k,bjd=t[j],rigid=r[j],v=a[0,j],even=a[1,j],odd=a[2,j],unshrunk_odd=v[2,j]))
    bg.save(H/f'synth_{label}_epochs.csv',rows)
    bg.save(H/f'synth_{label}_summary.csv',[output[key][0] for key in ['flat','wide']])
    bg.save(H/f'synth_{label}_detail.csv',led)
    print(d,flush=True)
if __name__=='__main__':
    synthetic(*[('ext',1800,.90),('ext17',1700,.90),('ext19',1900,.90),('extDry',1800,.97)][int(sys.argv[1])])
