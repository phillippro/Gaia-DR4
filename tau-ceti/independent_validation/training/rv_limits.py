"""Conditional fixed-period RV bounds and a Doppler positive control in nu Oph."""
from models import *
PERIODS=[160.,385.2,423.2,642.,1000.,2000.]
AU=149597870700.

def veclimit(x,t,v,w,period,rng,block):
    R=np.column_stack([np.cos(2*np.pi*(t-EPOCH)/period),np.sin(2*np.pi*(t-EPOCH)/period)])
    H=np.c_[x,R]
    A=H*w[:,None]
    Q=project(A)
    L=np.linalg.pinv(A)*w[None,:]
    b=L@v
    amp=np.linalg.norm(b[-2:])
    r=v-H@b
    lev=np.sum(Q**2,axis=1)
    adjusted=r/np.sqrt(1.-lev)
    # One sign per consecutive block of nights. The use of a confidence
    # ball for both Fourier coefficients is conservative for their norm.
    code=np.floor((t-t.min())/block)
    _,idx=np.unique(code,return_inverse=True)
    ng=int(idx.max()+1)
    S=rng.choice([-1.,1.],size=(BOOT,ng))
    unit=np.eye(ng)[idx]
    base=L[-2:]@(adjusted[:,None]*unit)
    shifts=S@base.T
    close((L@(v-H@b)),np.zeros(H.shape[1]),1.e-6)
    close((L[-2:]@(H@b+S[0,idx]*adjusted))-b[-2:],shifts[0],1.e-7)
    radius=np.quantile(np.linalg.norm(shifts,axis=1),.95)
    return dict(K=amp,radius=radius,K95=amp+radius,groups=ng,dof=len(t)-H.shape[1],
            rms=rms(r),wrms=np.sqrt(np.average(r*r,weights=w*w)),max_leverage=max(lev))

def nu_oph(a,st):
    t=a.t.to_numpy()
    cat=load('rv_archive').query('hip_id==88048').sort_values('pl_orbper')
    assert len(cat)==2
    F=[]
    for h in cat.itertuples():
        e=h.pl_orbeccen
        M=((t-h.pl_orbtper)/h.pl_orbper+.5)%1*2*np.pi-np.pi
        E=M.copy()
        for k in range(12):
            E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
        cosnu=(np.cos(E)-e)/(1.-e*np.cos(E))
        sinnu=np.sqrt(1-e*e)*np.sin(E)/(1.-e*np.cos(E))
        F.extend([cosnu+e,sinnu])
    # Same Keplerian phase functions with free amplitude and argument.
    X=np.column_stack([np.ones(len(t))]+F)
    v=a.rv.to_numpy()
    w=1./np.hypot(a.sigma.to_numpy(),5.)
    b=np.linalg.lstsq(w[:,None]*X,w*v,rcond=None)[0]
    r=v-X@b
    rec=[]
    for j,h in enumerate(cat.itertuples()):
        K=np.linalg.norm(b[1+2*j:3+2*j])
        scale=K*86400*h.pl_orbper*np.sqrt(1.-h.pl_orbeccen**2)/(2*np.pi*AU)*1000*st.parallax
        rec.append(dict(HD=st.HD,body=h.pl_name,P=h.pl_orbper,e=h.pl_orbeccen,t_peri=h.pl_orbtper,n=len(a),
                   rms_before=np.std(v),rms_after=rms(r),K_archive=h.pl_rvamp,K_fit=K,a_sini=scale))
    save('rv_positive',rec)
    save('rv_positive_trace',dict(jd=t,rv=v,predicted=X@b,first=X[:,1:3]@b[1:3],second=X[:,3:5]@b[3:5],offset=b[0],residual=r))
    print(pd.DataFrame(rec)[['body','K_archive','K_fit','rms_before','rms_after','a_sini']].round(3).to_string(index=False))

def run():
    data=load('rv_nights')
    assert data.n.sum()==802
    ctrl=controls().set_index('HD',drop=False)
    rows=[]
    rng=np.random.default_rng(10700384)
    for hd,a in data.groupby('HD'):
        f=ctrl.loc[hd]
        if hd==163917:
            nu_oph(a,f)
            continue
        cases=['standard','long_blocks','unweighted','quadratic']
        if hd==168723:
            cases+=['omit_early8']
        for case in cases:
            u=a if case!='omit_early8' else a[a.era!='early_label8']
            t=u.t.to_numpy()
            v=u.rv.to_numpy()
            w=1./np.hypot(u.sigma.to_numpy(),5.) if case!='unweighted' else np.ones(len(u))
            dt=(t-t.mean())/3652.5
            x=np.c_[pd.get_dummies(u.era,dtype=float),dt]
            if case=='quadratic':
                x=np.c_[x,dt**2]
            span=np.ptp(t)
            block=365.25 if case=='long_blocks' else 90.
            for d in PERIODS:
                b=veclimit(x,t,v,w,d,rng,block)
                scale=b['K95']*86400*d/(2*np.pi*AU)*1000*f.parallax
                rows.append(dict(case=case,HD=hd,hip_id=f.hip_id,tier=f.tier,days=d,
                     measurements=u.n.sum(),nightly=len(u),epochs=u.era.nunique(),span_yr=span/Y,
                     blocks_days=block,parallax=f.parallax,**b,asini95=scale,
                     max_i_for_300=np.rad2deg(np.arcsin(min(1.,scale/300.))),
                     max_i_for_600=np.rad2deg(np.arcsin(min(1.,scale/600.)))))
    save('rv_limits',rows)
    print(pd.DataFrame(rows).query('days==385.2')[['HD','case','nightly','span_yr','K','K95','asini95','max_i_for_300']].round(3).to_string(index=False))

if __name__=='__main__':
    run()

