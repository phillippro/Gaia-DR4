"""Descriptive sensitivity to which calibrators have evidence for companions.

No magnitude extrapolation. Keep the original 25 separate from the 99 colour
checks. Resample the same training stars across fits, preserving the numbers
in the four colour strata of the new evaluation sample.
"""
from study import *
from calibrate import eligible
from outer_archive import outer_stars
from target_checks import shape,DAYS
SPECS['drop_orbits']=Spec(cohort='no_orbit',nZ=ALLZ)
TRIALS=['old','visits','drop_orbits','screened_visits','orbit_visits']
SEED=23122603
def fits(p,m,idx):
    out={}
    for key in TRIALS:
        if key in NAMES:
            out[key]=coefs(m,key)
        else:
            out[key]=np.vstack([fit(p,m,key,p.train)]+[fit(p,m,key,j) for j in np.array_split(idx,20)])
        close(out[key][0],fit(p,m,key,p.train))
    return out
def evaluate(s,E,m,b):
    w=np.zeros((len(b),E.shape[1]))
    w[:,m]=1.
    w[:,2]=-b[:,:4]@s.H
    w[:,3:]=-b[:,4:]
    v=np.sqrt(np.maximum(0.,((w@(E.T@E/len(E)))*w).sum(1)))
    close(v[0],rms(errors(E,s,b[0],m)))
    return v
def group_score(gd,df,ix):
    v=gd[:,ix]
    z=df.iloc[ix]
    strata=z.batch+'_'+z.side
    rng=np.random.default_rng(SEED)
    blocks=[np.flatnonzero(strata.values==k) for k in sorted(strata.unique())]
    draws=np.column_stack([rng.choice(q,size=(BOOT,len(q))) for q in blocks])
    boot=np.median(np.take_along_axis(v[1:],draws,axis=1),axis=1)
    lo,hi=interval(boot)
    return dict(n=len(ix),median=np.median(v[0]),lo=lo,hi=hi,positive=int(np.sum(v[0]>0)),strata=len(blocks))
def run():
    p=original()
    sample=table('comparison_stars')
    d=sample[sample.batch.isin(['original','adjacent','outer'])].copy()
    df=d[d.method=='median'].reset_index(drop=True)
    assert len(df)==df.source_id.nunique()==124
    df.loc[df.tier=='screened_RV','tier']='screened'
    train=set(p.s.iloc[p.train].source_id)
    assert set(df.source_id).isdisjoint(train|{TAU,BETA})
    pool={s.sid:s for s in [p.stars[j] for j in p.all if j not in p.train]+cohort()+outer_stars()}
    assert set(pool)==set(df.source_id)
    idx=np.random.default_rng(TRAIN_SEED).choice(p.train,(BOOT,len(p.train)))
    mats={s.sid:s.held() for s in pool.values()}
    target=tau_star()
    A=wave(target.a,DAYS)[0]
    v=residual(target.X,A@shape())
    E=target.held()
    F=target.held(A)
    # Pair each independent whole-star draw with one draw of held group errors.
    idx_g=np.random.default_rng(23122531).integers(target.st.groups,size=(BOOT,target.st.groups))
    ind=np.eye(target.st.groups)[target.g-1]
    den=ind.sum(0)[idx_g].sum(1)
    def group_draw(e):
        return np.sqrt(np.take_along_axis((e**2)@ind,idx_g,axis=1).sum(1)/den)
    result=[]; tau=[]; rows=[]
    for m,method in enumerate(METHODS):
        scores={}
        par=fits(p,m,idx)
        dd=d[d.method==method].set_index('source_id').loc[df.source_id].reset_index()
        for name,b in par.items():
            inc=eligible(p,SPECS[name].cohort)[p.train]
            n=int(inc.sum())
            cond=int(sum(p.stars[j].A.shape[1]>0 for j in p.train[inc])) if SPECS[name].joint else 0
            pred=np.column_stack([evaluate(pool[i],mats[i],m,b) for i in df.source_id])
            scores[name]=pred
            if name in ['old','visits']:close(pred[0],dd['cv_'+name])
            for j,sid in enumerate(df.source_id):
                rows.append(dict(method=method,model=name,source_id=sid,hip_id=df.hip_id[j],batch=df.batch[j],
                                 tier=df.tier[j],cv=pred[0,j]))
            y=target.y[:,m]-target.corr(b[0])
            r=residual(target.X,y)
            cf=np.linalg.lstsq(residual(target.X,A),r,rcond=None)[0]
            z0=evaluate(target,E,m,b)
            z1=evaluate(target,F,m,b)
            gain_draw=group_draw(errors(E,target,b[1:],m))-group_draw(errors(F,target,b[1:],m))
            lower,upper=interval(gain_draw)
            if name=='visits':
                saved=table('tau_checks').query("model=='visits' and method==@method and fit=='base'").iloc[0]
                close([lower,upper],[saved.lo,saved.hi])
            d0=target.y[:,m]-target.corr(b)
            amp=d0@v/(v@v)
            lo,hi=interval(amp[1:])
            tau.append(dict(method=method,model=name,n_train=n,templates=cond,field=b[0,4],cv5=z0[0],cv9=z1[0],
                gain=z0[0]-z1[0],gain_lo=lower,gain_hi=upper,signed=amp[0],cal_lo=lo,cal_hi=hi,axis=np.linalg.norm(cf.reshape(2,2),ord=2)))
        for which,mask in [('original',df.batch=='original'),('new',df.batch!='original'),('combined',df.batch.notna())]:
            for tag in ['all','orbit','screened','caution']:
                ix=np.where(mask&((df.tier==tag)|(tag=='all')))[0]
                for name in TRIALS[1:]:
                    for ref in (['old'] if name=='visits' else ['visits','old']):
                        result.append(dict(method=method,sample=which,tier=tag,reference=ref,model=name,
                            **group_score(scores[ref]-scores[name],df,ix)))
        print(method,'complete',flush=True)
    store_table('host_strata',result)
    store_table('host_refits',rows)
    store_table('host_tau',tau)
    print(pd.DataFrame(tau).round(2).to_string(index=False))
    print(pd.DataFrame(result).query("sample=='new' and method=='median' and (model=='visits' or (tier=='all' and reference=='visits'))").round(3).to_string(index=False))
if __name__=='__main__':run()
