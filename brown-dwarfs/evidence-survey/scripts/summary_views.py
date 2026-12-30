"""Build portable result tables from the archived Slurm outputs.

Averaging is on the evidence scale within a model. The separate per-run
log odds, min/max and overlap diagnostics are retained. No stacking
of posterior draws or multiplying probabilities across alternative reductions.
"""
import pandas as pd
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
D=Path(__file__).resolve().parents[1]
R=D/'results';T=D/'tables';S=D/'spectral';G=D/'gl229'
NAMES={206893:'HD 206893',4747:'HD 4747',984:'HD 984',190406:'HR 7672',182488:'Gl 758',
       72946:'HD 72946',13724:'HD 13724',33632:'HD 33632',19467:'HD 19467',42581:'Gl 229',174429:'PZ Tel',176535:'HD 176535',112863:'HD 112863',206505:'HD 206505'}
def dataframe(file,**kw):
    # The literal word "null" denotes the model without a satellite.
    return pd.read_csv(file,keep_default_na=False,na_values=['','nan','NaN'],**kw)
def cat(base,pattern):
    return pd.concat([dataframe(p) for p in sorted(base.glob(pattern))],ignore_index=True)
def save(name,q):
    df=pd.DataFrame(q)
    df.to_csv(R/(name+'.csv'),index=False,float_format='%.11g')
    return df
def survey():
    inventory=cat(D/'inputs','inventory*.csv').set_index('HD')
    assert len(inventory)==15 and set(inventory.index)==set(NAMES)|{4113}
    inventory.loc[4113,'images_c']=0
    save('inventory_all',inventory.reset_index())
    ref=dataframe(T/'final_logz.csv')
    rep=dataframe(T/'final_runs.csv')
    s=dataframe(T/'supplement.csv')
    pars=dataframe(T/'final_parameters.csv')
    core=dataframe(R/'systems.csv').set_index('hd')
    if len(list(T.glob('added_summary_*.csv')))==4:
        more=cat(T,'added_summary_*.csv')
        bars=cat(T,'added_overlap_*.csv')
    else:more=pd.DataFrame(columns=['hd'])
    sparse=cat(T,'shortarc_summary*.csv') if len(list(T.glob('shortarc_summary*.csv')))==3 else pd.DataFrame(columns=['hd'])
    rows=[];runrows=[]
    for k,name in NAMES.items():
        inv=inventory.loc[k]
        def subset(q):return q[q.hd==k].sort_values('model')
        if k in core.index:
            z=subset(ref)
            runs=rep[rep.hd==k].pivot(index='model',columns='folder',values='logz')[['main','slice','third']].values
            x=pars[(pars.hd==k)&(pars.model==0)].set_index('key')
            mass=x.at['mb','median'];axis=x.at['a_au','median'];plx=x.at['plx','median']
            blo,bmed,bhi=core.loc[k,['BAR_B0_min','BAR_B0','BAR_B0_max']]
            group='primary'
        elif k==13724:
            z=s
            runs=z[['z1','z2','z3']].values
            mass=z.mass50.iloc[0];axis=z.a50.iloc[0];plx=z.plx50.iloc[0]
            group='extension';blo=bmed=bhi=np.nan
        elif k in sparse.hd.values:
            z=subset(sparse)
            runs=z[['z1','z2','z3']].values
            mass=z.mass50.iloc[0];axis=z.a50.iloc[0];plx=z.plx50.iloc[0]
            group='two dates';blo=bmed=bhi=np.nan
        elif k in more.hd.values:
            z=subset(more)
            runs=z[['z1','z2','z3']].values
            mass=z.MB50.iloc[0];axis=z.a50.iloc[0];plx=z.plx50.iloc[0]
            group='additional'
            w=bars[(bars.hd==k)&(bars.lo==0)&(bars.hi==2)].ln_ratio
            blo,bmed,bhi=w.min(),w.median(),w.max()
        else:continue
        assert np.array_equal(z.model.to_numpy(),np.arange(5))
        total=z.logz.to_numpy()
        assert abs(logsumexp(runs,axis=1)-np.log(3.)-total).max()<2.e-6
        d=total-total[0];v=runs-runs[:1];ba=d[2]-d[1]
        mix=np.logaddexp(d[2],d[3])-np.logaddexp(0.,d[1])
        if k in core.index:assert abs(mix-core.at[k,'lnMix'])<2.e-6
        q=dict(hd=k,name=name,group=group,images_B=inv.images_B,images_c=inv.images_c,coordinates=inv.image_coords,
           Gaia=inv.Gaia,Hip=inv.Hip,RV_A=inv.RV_ground+inv.RV_Gaia,RV_A_ground=inv.RV_ground,
           RV_A_Gaia=inv.RV_Gaia,mb_wide_Mj=mass,a_wide_au=axis,plx_mas=plx,
           z0=total[0],lnA0=d[1],lnB0=d[2],lnAB0=d[3],lnAA0=d[4],lnBA=ba,
           lnAB_A=d[3]-d[1],lnAB_AA=d[3]-d[4],lnMix=mix,BF_B0=np.exp(d[2]),BF_BA=np.exp(ba),BF_mix=np.exp(mix),
           lnB0_min=v[2].min(),lnB0_max=v[2].max(),BAR_min=blo,BAR_med=bmed,BAR_max=bhi)
        rows.append(q)
        for i in range(3):
            runrows.append(dict(hd=k,name=name,group=group,rep=i,lnB0=v[2,i],lnA0=v[1,i],lnAB0=v[3,i],lnAA0=v[4,i],
              lnBA=v[2,i]-v[1,i],lnMix=np.logaddexp(v[2,i],v[3,i])-np.logaddexp(0.,v[1,i])))
    save('survey',rows);save('survey_repeats',runrows)
def wilson(k,n):
    z=1.95996398454
    p=k/n;q=1.+z*z/n
    mid=(p+.5*z*z/n)/q;h=z*np.sqrt(p*(1.-p)/n+.25*z*z/n**2)/q
    return np.maximum(0.,mid-h),np.minimum(1.,mid+h)
def campaigns():
    x=cat(T,'timed_recovery_*.csv')
    c=cat(T,'timed_checks_*.csv')
    assert len(x)==106*16 and len(c)==106*4
    assert set(x.n)=={1024} and set(c.n0)=={4096}
    assert not x.duplicated(['hd','schedule','planet','m','p']).any()
    for col in ('detected','recovered'):
        x[col+'_lo'],x[col+'_hi']=wilson(x[col],x.n)
    c['lo'],c['hi']=wilson(c.B_false_count,c.n0)
    a=c.groupby(['hd','schedule'],as_index=False).agg(max_FPR=('B_false','max'),max_upper=('hi','max'),
            min_FPR=('B_false','min'),threshold=('threshold','mean'))
    x=x.merge(a,on=['hd','schedule'],validate='many_to_one')
    x['name']=x.hd.map(NAMES)
    x['plan']=x.schedule.map(lambda s:s.rsplit('_',2)[0])
    x['precision']=x.schedule.map(lambda s:np.nan if s=='current' else float(s.rsplit('_',2)[1]))
    x['offset']=x.schedule.map(lambda s:s.split('_')[-1])
    x['nvisit']=x.plan.map({'general':6,'conditional':6,'w12_2':12,'w16_3':16,'current':0})
    assert not x.nvisit.isna().any()
    view=['hd','name','plan','nvisit','precision','offset','m','p','planet','n','detect','recover',
          'detected_lo','detected_hi','recovered_lo','recovered_hi','A_seen','both','hill_fraction','stable_n',
          'stable_recover','max_FPR','max_upper','threshold']
    save('power',x[view])
    save('false_positives',c[['hd','schedule','catalog','n0','threshold','B_false_count','B_false','lo','hi','blocked',
          'B_false_gaussian_cut','observed_score','observed_peak','p_observed']])
    q=c[c.schedule=='current']
    save('observed_screen',q.pivot_table(index='hd',columns='catalog',values='p_observed').join(
        q.groupby('hd')[['observed_peak','observed_score','threshold','obs_veto','star_peak','star_score','star_threshold']].first()).reset_index())
    p=cat(T,'paired_test_*.csv')
    assert len(p)==7700
    cols=['mode','n','scenario','channel','lo','hi','sky_B','sky_c','vel_B','vel_A','rho','velocity_offset']
    avg=p.groupby(cols,as_index=False,dropna=False).agg(n_folds=('train','count'),acc=('accuracy','mean'),
         acc_min=('accuracy','min'),acc_max=('accuracy','max'),left=('left','mean'),right=('right','mean'),
         auc=('auc','mean'),log_gain=('log_gain','mean'),min_ess=('min_ess','min'),n_per=('n_per','min'))
    assert (avg.n_folds==2).all()
    save('pair_validation',avg)
if __name__=='__main__':
    campaigns()
    survey()
