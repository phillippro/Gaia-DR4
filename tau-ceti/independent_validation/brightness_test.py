"""Apply the frozen instrument fit to neighbouring magnitudes with similar colour."""
from study import *
from brightness_archive import reduce,brightness_stars,D
from outer_test import labels
from transfer import summaries,effects
from colour import estimate_field
from companion_checks import orbit_record

SEED=23122571
TAGS=['raw','old','visits','capped']
def params(s,m,key):
    if key!='capped':return coefs(m,key)
    b=coefs(m,'visits').copy()
    b[:,0]+=b[:,1]*(np.clip(s.st.G,2.81,3.81)-s.st.G)
    return b
def run(D=D,batch='brightness',count=55,reduce=reduce,get=brightness_stars,seed=SEED):
    reduce()
    a=labels(D,batch,count)
    s0=get()
    assert list(a.source_id)==[s.sid for s in s0]
    ctrl=table('lick',ROOT/'training/inputs')
    store_table('lick',ctrl[ctrl.hip_id.isin(table('candidates',D).hip_id)],D)
    log=[];rows=[];summary=[];traces=[];known=[]
    grid=GRID
    cases={(m,k):[] for m in METHODS for k in TAGS}
    for i,s in enumerate(s0):
        q=project(s.X)
        M=np.eye(len(q))-q@q.T
        W=project(M@wave(s.a,grid)).transpose(0,2,1)
        E=s.held();K=E.T@E/len(E)
        v=s.a.copy();v['G']=s.st.G;v['color']=s.st.color
        for m,method in enumerate(METHODS):
            bb=np.array([params(s,m,key)[0] for key in TAGS])
            D0=effects(s,m,bb)
            change=D0[0]-D0
            row_model(s,m)
            y=s.y[:,m]-s.corr(bb)
            fitted=np.sum((W@y.T)**2,axis=1).T/np.sum((y@M)**2,axis=1)[:,None]
            field=estimate_field(s,m,bb[TAGS.index('visits')])
            for j,key in enumerate(TAGS):
                b=params(s,m,key)
                w=np.zeros((len(b),K.shape[1]));w[:,m]=1.
                w[:,2]=-b[:,:4]@s.H;w[:,3:]=-b[:,4:]
                scores=np.sqrt(np.maximum(0.,np.sum((w@K)*w,axis=1)))
                cases[method,key].append(scores)
                close(scores[0],rms(errors(E,s,b[0],m)))
                peak=grid[fitted[j].argmax()]
                log.append(dict(source_id=s.sid,hip_id=s.hip,method=method,side=s.st.split,tier=a.tier[i],
                    model=key,cv=scores[0],G=s.st.G,color=s.st.color,fov_fit=field,
                    mean_bias=np.mean(s.corr(b[0])),D385=change[j,1],
                    contrast=change[j,1]-.5*(change[j,0]+change[j,2]),peak=peak,
                    near30=abs(peak-Y)<=30,power=np.max(fitted[j])))
                if key in ['visits','capped']:
                    v[method+'_'+key+'_bias_uas']=s.corr(b[0])
                if not (D/'rv_archive.tsv').exists():continue
                for u in table('rv_archive',D).query('hip_id==@s.hip').itertuples():
                    if not np.isfinite(u.pl_orbper):continue
                    r=wave(s.a,u.pl_orbper)[0]
                    if np.isfinite(u.pl_orbeccen) and np.isfinite(u.pl_orbtper):
                        r=kepler(s.a,u.pl_orbper,u.pl_orbeccen,u.pl_orbtper)
                    known.append(orbit_record(s,method,m,key,s.X,r,None,u.pl_name,u.pl_orbper,'NASA',coefficients=b[0]))
        traces.append(v)
    df=pd.DataFrame(log)
    for method in METHODS:
        for side in ['all','bright','faint','blue','red','screened','orbit','caution','unknown']:
            j=np.arange(len(a)) if side=='all' else np.flatnonzero(a.side.eq(side)|a.tier.eq(side))
            if not len(j): continue
            idx=np.random.default_rng(seed).integers(len(j),size=(BOOT,len(j)))
            for old,new in [('raw','visits'),('old','visits'),('visits','capped'),('raw','capped'),('raw','old')]:
                orig=np.stack(cases[method,old],axis=1)[:,j]
                test=np.stack(cases[method,new],axis=1)[:,j]
                x=df[(df.method==method)&(df.model==new)&(df.source_id.isin(a.source_id.iloc[j]))]
                summary.append(dict(method=method,sample=side,reference=old,model=new,
                    before=np.median(orig[0]),after=np.median(test[0]),**summaries(orig-test,idx),
                    median_contrast=x.contrast.median(),near30=int(x.near30.sum())))
    out=pd.DataFrame(summary)
    store_table(batch+'_individual',df)
    store_table(batch+'_visits',pd.concat(traces,ignore_index=True))
    if len(known):store_table(batch+'_rv_periods',known)
    store_table(batch+'_summary',out)
    wide=a[['source_id','hip_id','HD','SpType','side','tier','evidence','phot_g_mean_mag','bp_rp',
          'parallax','ruwe','visits','groups','gate4','saturated']].copy()
    z=df[df.method=='median'].pivot(index='source_id',columns='model',values='cv')
    z.columns=['cv_'+k for k in z.columns]
    wide=wide.merge(z.reset_index(),on='source_id',validate='one_to_one')
    wide['gain']=wide.cv_old-wide.cv_visits
    wide['cap_gain']=wide.cv_visits-wide.cv_capped
    store_table(batch+'_stars',wide)
    if batch!='brightness':return s0,a,out,df
    check=out.query("model=='visits' and reference=='raw'").set_index(['method','sample'])
    decision={}
    for k in ('faint','bright'):
        if ('median',k) not in check.index:
            decision[k]=dict(n=0,support=False)
            continue
        x=check.loc['median',k];w=check.loc['weighted',k]
        decision[k]=dict(n=int(x.n),adequate=x.n>=15,lo=x.lo,weighted_gain=w['median'],
                       support=bool(x.n>=15 and x.lo>0 and w['median']>=0))
    dump('brightness_decision',decision)
    print(out.query("method=='median' and sample in ['faint','bright']").round(2).to_string(index=False))
    print(decision,flush=True)
    return s0,a,out,df
if __name__=='__main__':run()

