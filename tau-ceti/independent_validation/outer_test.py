"""Evaluate the separately locked colour interaction on new sources."""
from study import *
from colour import adapted,estimate_field
from transfer import summaries,effects
from outer_archive import outer_stars,reduce
from recover import directions

SAMPLES=['all','blue','red']
SCENARIOS=NAMES+['interaction','interaction_G']
D=ROOT/'outer'
SEED=23122541
N=512
def labels(D=D,batch="outer",count=101):
    a=table('roster',D)
    info=table('identities',D).drop(columns=['dr3_ra','dr3_dec','ra','dec'])
    a=a.merge(info,on=['source_id','side','hip_id'],how='left',validate='one_to_one')
    assert len(a)==count and a.HD.notna().all()
    a['hip_flag']=a.MultFlag.fillna('').str.strip().ne('')
    a['spec_flag']=a.SpType.str.contains(r'SB|\+',na=False)
    a['NSS']=a.DR3_NSS.notna()
    a['accel']=a.chisq>5.991
    a['HGCA_missing']=a.chisq.isna()
    a['cepheid']=a.HD.isin([37350,52973,84810,187929])
    orbit=['SB9','ORB6','planet_archive']
    warn=['hip_flag','spec_flag','WDS_close','NSS','accel','cepheid']
    a['tier']=np.select([a[orbit].any(axis=1),a[warn].any(axis=1),a.HGCA_missing],['orbit','caution','unknown'],'screened')
    a['evidence']=['|'.join(k for k in orbit+warn+['HGCA_missing','WDS_any'] if r[k]) or 'no_hit' for _,r in a.iterrows()]
    store_table(batch+'_roster',a)
    return a[a.status=='included'].reset_index(drop=True)
def detection(s,m,B,unit):
    A=wave(s.a,385.2)[0]
    Q=project(s.X)
    M=np.eye(len(s.X))-Q@Q.T
    trials=wave(s.a,GRID)
    q=project(M@trials).transpose(0,2,1)
    y=s.y[:,m]-s.corr(B)
    P=q@y.T
    inj=(600.*unit@(q@A).reshape(-1,4).T).reshape(N,len(GRID),4)
    norm=np.einsum('ijk,ijk->ij',inj,inj)
    inner=np.einsum('ijk,jkl->lij',inj,P)
    chosen=np.argmax(norm[None,:,:]+2*inner+np.sum(P**2,axis=1).T[:,None,:],axis=2)
    # Paired tests of fixed-period coefficient preservation and best frequency.
    for j,b in enumerate(B):
        t=np.c_[s.X,A]
        measured=np.linalg.lstsq(t,np.c_[y[j],y[j]+A@(600*unit[0])],rcond=None)[0][-4:]
        close(measured[:,1]-measured[:,0],unit[0]*600.,1.e-6)
        c=chosen[j,0]
        obs=y[j]+A@(600*unit[0])
        direct=residual(s.X,obs)-residual(np.c_[s.X,trials[c]],obs)
        close(direct@direct,np.sum((P[c,:,j]+inj[0,c])**2),1.e-4)
    return abs(GRID[chosen]/385.2-1)<=.02

def scores(s,m,name,E):
    b=adapted(s,m,name,full=True)
    w=np.zeros((len(b),E.shape[1]))
    w[:,m]=1.
    w[:,2]=-b[:,:4]@s.H
    w[:,3:]=-b[:,4:]
    out=np.sqrt(np.maximum(0.,np.sum((w@(E.T@E/len(E)))*w,axis=1)))
    close(out[0],rms(errors(E,s,b[0],m)))
    return out
def run():
    lock()
    a=labels()
    st=outer_stars()
    assert list(a.source_id)==[s.sid for s in st]
    rng=np.random.default_rng(23122542)
    summary=[]
    details=[]
    visits=[]
    pairs=[('visits','interaction'),('old','visits'),('G_only','visits_G'),('visits_G','interaction_G'),
           ('raw','visits'),('raw','old'),('raw','G_only'),('raw','interaction'),('old','interaction')]
    trial={m:{key:[] for key in SCENARIOS} for m in METHODS}
    for j,s in enumerate(st):
        unit=directions(rng,N)
        E=s.held()
        v=s.a.copy()
        v['G']=s.st.G
        v['color']=s.st.color
        for m,method in enumerate(METHODS):
            b=np.stack([adapted(s,m,k) for k in SCENARIOS])
            hit=detection(s,m,b,unit)
            field=estimate_field(s,m,adapted(s,m,'visits'))
            row_model(s,m)
            before=effects(s,m,b)
            d=before[0]-before
            for k,name in enumerate(SCENARIOS):
                cv=scores(s,m,name,E)
                trial[method][name].append(cv)
                bias=s.corr(b[k])
                if name in ('visits','interaction'):
                    v[method+'_'+name+'_bias_uas']=bias
                details.append(dict(source_id=s.sid,hip_id=s.hip,side=s.st.split,tier=a.tier[j],method=method,
                     model=name,cv=cv[0],fov_fit=field,fov_applied=b[k,4],mean_bias=np.mean(bias),
                     hits=hit[k].sum(),trials=N,fraction=hit[k].mean(),
                     gained=(hit[k]&~hit[SCENARIOS.index('visits')]).sum(),
                     lost=(~hit[k]&hit[SCENARIOS.index('visits')]).sum(),
                     D385=d[k,1],contrast=d[k,1]-.5*(d[k,0]+d[k,2])))
        visits.append(v)
        if (j+1)%10==0:print('Outer recovery',j+1,'/',len(st),flush=True)
    store_table('outer_visits',pd.concat(visits,ignore_index=True))
    df=pd.DataFrame(details)
    store_table('outer_individual',df)
    for method in METHODS:
        C={k:np.stack(v,axis=1) for k,v in trial[method].items()}
        hit={k:df[(df.method==method)&(df.model==k)].set_index('source_id').loc[a.source_id].fraction.to_numpy()
             for k in SCENARIOS}
        for side in SAMPLES+['screened','caution','orbit','unknown']:
            j=np.arange(len(a)) if side=='all' else np.flatnonzero(a.side.eq(side)|a.tier.eq(side))
            if not len(j):continue
            idx=np.random.default_rng(SEED).integers(len(j),size=(BOOT,len(j)))
            for old,new in pairs:
                gain=(hit[new]-hit[old])[j]
                l,h=interval(gain[idx].mean(1))
                summary.append(dict(method=method,sample=side,reference=old,model=new,
                    before=np.median(C[old][0,j]),after=np.median(C[new][0,j]),
                    **summaries(C[old][:,j]-C[new][:,j],idx),hit_old=hit[old][j].mean(),hit_new=hit[new][j].mean(),
                    change=gain.mean(),change_lo=l,change_hi=h))
    t=pd.DataFrame(summary)
    store_table('outer_summary',t)
    wide=a[['source_id','hip_id','HD','SpType','side','tier','evidence','phot_g_mean_mag','bp_rp',
          'parallax','ruwe','visits','groups','gate4','saturated']].copy()
    x=df[df.method=='median']
    d=x.pivot(index='source_id',columns='model',values='cv')
    d.columns=['cv_'+k for k in d.columns]
    wide=wide.merge(d.reset_index(),on='source_id',validate='one_to_one')
    wide['gain']=wide.cv_old-wide.cv_visits
    wide['extra_gain']=wide.cv_visits-wide.cv_interaction
    u=x[x.model=='interaction'][['source_id','fov_fit','fov_applied']]
    store_table('outer_stars',wide.merge(u,on='source_id',validate='one_to_one'))
    test=t[(t.method=='median')&(t.reference=='visits')&(t.model=='interaction')].set_index('sample')
    criterion=dict(adequate=all(k in test.index and test.at[k,'n']>=10 for k in SAMPLES[1:]),
        positive=test.at['all','lo']>0,nonnegative_both=all(k in test.index and test.at[k,'median']>=0 for k in SAMPLES[1:]),
        signal=all(k in test.index and test.at[k,'change']>=-.02 for k in SAMPLES[1:]))
    dump('outer_decision',dict(conditions=criterion,support_interaction=all(criterion.values()),
          size=len(a),visits=a.visits.sum(),ccd=a.ccd.sum(),groups=a.groups.sum()))
    print(test.round(4).to_string(),flush=True)
    print(criterion,flush=True)

if __name__=='__main__':
    reduce()
    run()
