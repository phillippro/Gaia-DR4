"""A single training-only field-of-view interaction and diagnostics of the first replication."""
from study import *
from transfer import summaries
from itertools import product
def color_scale(c):
    return np.clip(np.asarray(c)-1.045,-.8,.8)

def theta(p,m,idx,B):
    # Training covariances of all visit variables, after removal of X and the AL constant.
    idx=np.atleast_2d(idx)
    u=np.atleast_2d(B)
    assert len(u)==len(idx) and set(idx.ravel()).issubset(p.train)
    C=p.C[:,0]
    w=1./np.maximum(C[idx,m,m],300.**2)
    v=color_scale(p.s.color.to_numpy())[idx]
    # F is the first column of Z, after the two y reductions.
    d=C[idx,2,m]-np.einsum('bki,bi->bk',C[idx,2,2:],u[:,4:])
    return np.sum(v*w*d,axis=1)/np.sum(v*v*w*C[idx,2,2],axis=1)

def slopes():
    p=original()
    idx=np.random.default_rng(TRAIN_SEED).choice(p.train,(BOOT,len(p.train)))
    rows=[]
    for m,method in enumerate(METHODS):
        b=coefs(m,'visits')
        close(b[:,4:],coefs(m,'visits_G')[:,4:])
        x=np.r_[theta(p,m,p.train,b[0]),theta(p,m,idx,b[1:])]
        # Direct verification of the projected per-star regression.
        num=den=0.
        for j in p.train:
            s=p.stars[j]
            t=residual(np.c_[s.X,np.ones(s.st.n)],np.c_[s.y[:,m]-s.corr(b[0]),s.Z[:,0]*color_scale(s.st.color)])
            w=1/((s.st.n-6)*max(p.C[j,0,m,m],300.**2))
            num+=w*t[:,0]@t[:,1]
            den+=w*t[:,1]@t[:,1]
        close(x[0],num/den,1.e-9)
        lo,hi=interval(x[1:])
        test=table('stellar',ROOT/'training/inputs').query('split=="target"').iloc[0]
        rows.append(dict(method=method,theta=x[0],lower=lo,upper=hi,tau_adjustment=x[0]*color_scale(test.color),
                         fov_at_blue=b[0,4]-.8*x[0],fov_at_tau=b[0,4]+x[0]*color_scale(test.color),
                         fov_at_red=b[0,4]+.8*x[0],fov_unchanged=b[0,4]))
        yield x,rows
def set_slopes():
    all_theta=[]
    for x,rows in slopes():all_theta.append(x)
    np.savez_compressed(O/'theta.npz',x=np.stack(all_theta))
    store_table('theta',rows)
    print(pd.DataFrame(rows).round(3).to_string(index=False),flush=True)
@lru_cache(None)
def get_slopes():
    return np.load(O/'theta.npz')['x']
def adapted(s,m,name,full=False):
    base={'interaction':'visits','interaction_G':'visits_G'}.get(name,name)
    b=coefs(m,base)
    if not full:b=b[0]
    if name==base:return b
    b=b.copy()
    x=get_slopes()[m]
    if not full:x=x[0]
    b[...,4]+=x*color_scale(s.st.color)
    return b
def estimate_field(s,m,b):
    X=np.c_[s.X,np.ones(len(s.X))]
    y=residual(X,s.y[:,m]-s.corr(b))
    f=residual(X,s.Z[:,0])
    return b[4]+f@y/(f@f)

def detector(s):
    return np.r_[np.bincount(s.a.fov,minlength=3)[1:]/len(s.X),
                 np.bincount(s.a.row,minlength=8)[1:]/len(s.X)]
def sky(ra,dec):
    a,b=np.deg2rad([ra,dec])
    return np.column_stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])

def diagnostic():
    p=original()
    stars=cohort()
    v=table('stars').set_index('source_id').loc[[s.sid for s in stars]]
    r=table('roster').set_index('source_id').loc[v.index]
    z=sky(r.ra.to_numpy(),r.dec.to_numpy())
    S=sky(p.s.ra.to_numpy(),p.s.dec.to_numpy())[p.train]
    U=np.stack([detector(p.stars[j]) for j in p.train])
    details=[]
    for i,s in enumerate(stars):
        D=detector(s)
        angle=np.degrees(np.arccos(np.clip(S@z[i],-1,1)))
        dist=np.sqrt(np.sum((np.sqrt(D)-np.sqrt(U))**2,axis=1))
        domain={'all':p.train,'sky_minus10':p.train[np.argsort(angle)[10:]],
          'sky_minus20deg':p.train[angle>=20.],'detector_minus10':p.train[np.argsort(dist)[10:]],
          'without_flagged_orbits':p.train[~p.s.orbit.iloc[p.train].to_numpy(bool)],
          'screened_train':p.train[p.s.screened.iloc[p.train].to_numpy(bool)]}
        Q=s.held()
        for m,method in enumerate(METHODS):
            for key,tr in domain.items():
                old=fit(p,m,'old',tr)
                new=fit(p,m,'visits',tr)
                slope=theta(p,m,tr,new)[0]
                changed=new.copy()
                changed[4]+=slope*color_scale(s.st.color)
                if key=='all':close(changed,adapted(s,m,'interaction'))
                score=lambda b:rms(errors(Q,s,b,m))
                base=score(old)
                after=score(new)
                only=old.copy()
                only[4]=new[4]
                field=score(only)
                without=new.copy()
                without[4]=0.
                details.append(dict(source_id=s.sid,hip_id=s.hip,side=s.st.split,tier=v.iloc[i].tier,
                    G=s.st.G,color=s.st.color,method=method,training=key,n_train=len(tr),
                    fov1=D[0],row_diversity=1./np.sum(D[2:]**2),nearest_deg=angle.min(),
                    fov_fit=estimate_field(s,m,new),fov_frozen=new[4],fov_new=changed[4],
                    base=base,visits=after,gain=base-after,field_only_gain=base-field,remove_field_cost=score(without)-after,
                    interaction=score(changed),extra_gain=after-score(changed)))
    f=pd.DataFrame(details)
    store_table('diagnostics',f)
    rows=[]
    for (method,k),d in f.groupby(['method','training']):
        for side in ['all','blue','red']:
            for tier in ['all','screened','caution','orbit']:
                t=d.copy()
                if side!='all':t=t[t.side==side]
                if tier!='all':t=t[t.tier==tier]
                if len(t)==0:continue
                rows.append(dict(method=method,training=k,sample=side,tier=tier,n=len(t),nmin=t.n_train.min(),nmax=t.n_train.max(),
                    **{c:np.median(t[c]) for c in ['gain','field_only_gain','remove_field_cost','fov_fit','fov_frozen','fov_new',
                        'fov1','row_diversity','nearest_deg','extra_gain']},better=(t.gain>0).sum(),better_chromatic=(t.extra_gain>0).sum()))
    out=pd.DataFrame(rows)
    store_table('diagnostic_summary',out)
    print(out[(out.method=='median')&(out.tier=='all')&(out.training=='all')].round(2).to_string(index=False),flush=True)
    # Exploratory test of heterogeneity, preserving common training draws.
    cases=[]
    for m,method in enumerate(METHODS):
        entry=f[(f.method==method)&(f.training=='all')]
        test=np.stack([rms(errors(s.held(),s,coefs(m,'old'),m),axis=1)-
                       rms(errors(s.held(),s,coefs(m,'visits'),m),axis=1) for s in stars],axis=1)
        close(test[0],entry.gain.to_numpy())
        side=entry.side.to_numpy()
        rng=np.random.default_rng(23122544)
        for tier in ['all','screened','caution','orbit']:
            vals=[]
            for k in ['blue','red']:
                j=np.flatnonzero((side==k)&((tier=='all')|(entry.tier.to_numpy()==tier)))
                if min(len(j),1)==0:break
                draws=rng.choice(j,(BOOT,len(j)))
                vals.append(np.r_[np.median(test[0,j]),np.median(np.take_along_axis(test[1:],draws,axis=1),axis=1)])
            if len(vals)==2:
                delta=vals[0]-vals[1]
                lo,hi=interval(delta[1:])
                cases.append(dict(method=method,tier=tier,blue_minus_red=delta[0],lo=lo,hi=hi))
    store_table('subgroup_differences',cases)
if __name__=='__main__':
    set_slopes()
    diagnostic()
