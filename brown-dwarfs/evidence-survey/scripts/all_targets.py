"""Summarize the 20-system extension using like-for-like likelihood ratios.
Ratios B/0 and AB/A are estimated directly for the 14 shared surveys. The
median of the repeated bridge estimates is a diagnostic resistant to a
missed mode in one run. HD 4113 already has a stellar planet. Gl 229 wide-only
is a screen before the original resolved observations are brought in. For the
young cases, pair the same draws and integrate corrected log evidence first.
"""
from summary_views import *
Y=D/'young';t=Y/'tables'
Ynames={'hd1160':'HD 1160','hr3549':'HR 3549','hip64892':'HIP 64892','hip81208':'HIP 81208','gqlup':'GQ Lup'}
def collect():
    u=cat(T,'ratio_*_*.csv');u['rep']=u.folder
    v=cat(T,'added_overlap_*.csv');v['direct']=v.nested
    x=cat(T,'shortarc_overlap_*.csv');x['rep']=x.key
    a=dataframe(T/'altbar_16.csv');a['direct']=a.nested
    res=pd.concat([u,v,x,a],ignore_index=True)
    assert set(res.hd)==set(NAMES)
    assert not res.duplicated(['hd','rep','lo','hi']).any()
    rows=[]
    for (k,l,h),q in res.groupby(['hd','lo','hi']):
        z=q.ln_ratio;B=q.overlap
        rows.append(dict(hd=k,name=NAMES[k],lo=l,hi=h,n=len(z),lnBF=z.median(),BF=np.exp(z.median()),
               lnLow=z.min(),lnHigh=z.max(),spread=np.ptp(z.to_numpy()),overlap=B.median(),min_overlap=B.min(),
               direct_min=q.direct.min(),direct_max=q.direct.max()))
    return save('ratios',rows)
def young():
    primary=cat(t,'adapt_base_*.csv')
    assert len(primary)==75
    primary=primary.assign(task=primary['index'],case='initial')
    tested=sorted(t.glob('refine_*.csv'))
    if tested:primary=pd.concat([primary,cat(t,'refine_*.csv')],ignore_index=True)
    assert not primary.duplicated(['target','case','rep','j']).any()
    allres=[]
    for (k,case),v in primary.groupby(['target','case']):
        reps=v.rep.unique()
        z=v.pivot(index='j',columns='rep',values='lnZ')
        assert np.isfinite(z.values).all()
        avg=pd.Series(logsumexp(z.values,axis=1)-np.log(len(reps)),index=z.index)
        a=v[v.j==0]
        info=dict(name=Ynames[k],key=k,test=case,n=len(reps),N=v.N.sum(),min_ess=v.ess.min(),min_noise_eff=v.noise_eff.min(),
                  max_weight=v.maxweight.max(),max_noise=v.peak_noise.max(),MB=a.MB50.median(),plx=a.parallax50.median(),
                  axis=a.axis50.median(),baseline=avg[0])
        for l,h,key in [(0,2,'B0'),(1,3,'ABA'),(0,1,'A0'),(0,3,'AB0'),(0,4,'AA0'),(1,2,'BA')]:
            if h not in z.index or l not in z.index:continue
            d=z.loc[h]-z.loc[l]
            info.update({key:avg[h]-avg[l],key+'_min':d.min(),key+'_max':d.max()})
        allres.append(info)
    return save('young_repeats',allres)
def general():
    r=collect();inv=dataframe(R/'inventory_all.csv').set_index('HD')
    table=dataframe(R/'survey.csv')
    out=[]
    for a in table.itertuples():
        x=r[r.hd==a.hd]
        def f(l,h):
            q=x[(x.lo==l)&(x.hi==h)];assert len(q)==1
            return q.iloc[0]
        b,t,g,e=f(0,2),f(1,3),f(0,1),f(1,4)
        method='Bennett'
        out.append(dict(id=str(a.hd),name=a.name,group=a.group,nB=a.images_B,nC=a.images_c,GaiaA=a.Gaia,HipA=a.Hip,RVA=a.RV_A,
           GaiaC=0,RVB=0,RVd=0,MB=a.mb_wide_Mj,plx=a.plx_mas,axis=a.a_wide_au,method=method,
           baseline='wide' if a.hd!=206893 else 'wide + c',lnB=b.lnBF,lnB_min=b.lnLow,lnB_max=b.lnHigh,
           lnBonA=t.lnBF,lnBonA_min=t.lnLow,lnBonA_max=t.lnHigh,lnA=g.lnBF,lnA_min=g.lnLow,lnA_max=g.lnHigh,
           lnAAonA=e.lnBF,overlapB=b.min_overlap,overlapAB=t.min_overlap,overlapA=g.min_overlap,overlapAA=e.min_overlap,
           repeats=b.n,alt_nested=a.lnB0))
    x=cat(T,'planet4113_bar_*.csv');d=dataframe(T/'planet4113_summary.csv').iloc[0];q=inv.loc[4113]
    w=x[x.j==3];z=x[x.j==4]
    assert len(w)==len(z)==3
    out.append(dict(id='4113',name='HD 4113',group='known planet',nB=q.images_B,nC=0,GaiaA=q.Gaia,HipA=q.Hip,
            GaiaC=0,RVB=0,RVd=0,RVA=q.RV_ground+q.RV_Gaia,MB=d.MC50,plx=d.plx50,axis=d.a50,method='Bennett',baseline='wide + b',
            lnB=w.adjacent.median(),lnB_min=w.adjacent.min(),lnB_max=w.adjacent.max(),lnA=z.adjacent.median(),
            lnA_min=z.adjacent.min(),lnA_max=z.adjacent.max(),overlapB=w.overlap.min(),overlapA=z.overlap.min(),repeats=len(w),
            alt_nested=dataframe(T/'planet4113_summary.csv').iloc[1].delta))
    if len(list(T.glob('both4113_path*.csv')))==3:
        p=cat(T,'both4113_path*.csv')
        a=p[p.j==4].sort_values('rep')
        b=p[p.j==3].sort_values('rep')
        assert len(a)==len(b)==3 and a.overlap.min()>.05
        out[-1].update(lnBonA=a.ln.median(),lnBonA_min=a.ln.min(),lnBonA_max=a.ln.max(),overlapAB=a.overlap.min())
        c=a[['rep','ln','overlap','err','independent','noncross','hill']].copy()
        c['through_star']=a.ln.to_numpy()+z.sort_values('rep').adjacent.to_numpy()
        c['through_C']=b.ln.to_numpy()+w.sort_values('rep').adjacent.to_numpy()
        c['closure']=c.through_star-c.through_C
        save('both4113',c)
    extra=young();hi=dataframe(Y/'data/inventory.csv')
    for a in hi.itertuples():
        v=extra[extra.key==a.key]
        u=v[v.test=='initial'].iloc[0];b=v[(v.test=='base')&(v.n==3)]
        pick=b.iloc[0] if len(b) else u
        out.append(dict(id=a.key,name=Ynames[a.key],group='young',nB=a.B,nC=a.C,GaiaA=a.Gaia_A,HipA=a.Hip_A,RVA=a.RV_A,
            GaiaC=a.Gaia_C,RVB=a.RV_B,RVd=a.contrasts,MB=pick.MB,plx=pick.plx,axis=pick.axis,method='paired Sobol' if len(b) else 'initial Sobol',
            baseline='wide',lnB=pick.B0,lnB_min=pick.B0_min,lnB_max=pick.B0_max,lnBonA=pick.ABA,lnBonA_min=pick.ABA_min,lnBonA_max=pick.ABA_max,
            lnA=pick.A0,lnA_min=pick.A0_min,lnA_max=pick.A0_max,lnAAonA=pick.AA0-pick.A0,repeats=pick.n,alt_nested=np.nan))
    y=pd.DataFrame(out)
    assert len(y)==len(set(y.id))==20 and y.lnB.notna().all()
    y['BF_B0']=np.exp(y.lnB);y['BF_AB_A']=np.exp(y.lnBonA);y['BF_A0']=np.exp(y.lnA)
    # An estimate of A/0 is not needed to bracket the equal-host-odds
    # mixture: it must lie between B/0 and AB/A, for any prior on A.
    y['host_low']=y[['BF_B0','BF_AB_A']].min(axis=1);y['host_high']=y[['BF_B0','BF_AB_A']].max(axis=1)
    y['RV_B_nights']=np.where(y.id=='gqlup',11,0)
    y.loc[y.id=='42581','baseline']='wide with unresolved binary motion'
    y.loc[y.lnBonA.isna(),['host_low','host_high']]=np.nan
    save('all_targets',y)
    print(y[['name','lnB','lnB_min','lnB_max','lnBonA','lnA','method']].round(3).to_string(index=False))
    print(y[['nB','nC','GaiaA','HipA','RVA','GaiaC','RVB','RVd']].sum().to_dict())
if __name__=='__main__':general()
