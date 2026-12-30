"""Merge both cluster products without converting source identifiers to floating point."""
from pathlib import Path
import numpy as np,pandas as pd,json,gzip,sys
from scipy.stats import beta
def collect(sides=(0,1)):
 x=pd.read_csv('input/sample.csv',dtype={'source_id':str}).set_index('source_id')
 out=[];folds=[]
 for side in sides:
    with gzip.open('output/results%d.json.gz'%side) as f:data=json.load(f)
    assert data['side']==side and set(data['stars'])==set(x.index[x.side==side])
    fpath=Path('output/retry%d.json.gz'%side)
    retries=json.load(gzip.open(fpath)) if fpath.exists() else {}
    last=Path('output/final%d.json.gz'%side)
    if last.exists():
        for sid,q in json.load(gzip.open(last)).items():
            assert sid in retries
            retries[sid].update(q)
    assert set(retries)<=set(data['stars'])
    for sid,g in data['stars'].items():
        old=g['al'];alt=retries.get(sid,{})
        for key in ('al','deep','stress','joint','dynamics'):
            if key in alt:g[key]=alt[key]
        row=dict(source_id=sid,retried=(sid in retries),rescued=('al' in alt),pass1_k2=old['k2_ok'],pass1_k3=old['k3_ok'],pass1_bic=old['bic'])
        if alt.get('extended'):
            row.update(extP=alt['extended'][0]['p'],ext_e=alt['extended'][0]['e'],ext_bic=alt['extended'][0]['bic'])
        for key,vals in g.items():
            if vals is None:continue
            for k,value in vals.items():
                if k in ('k2_z','k3_z','elements','coeff','trials','source_id'):continue
                if k=='folds':
                    for f in value:folds.append(dict(source_id=sid,**f))
                    continue
                if k=='runtime':k=key+'_seconds'
                assert k not in row,k
                row[k]=value
        out.append(row)
 a=pd.DataFrame(out).set_index('source_id')
 z=x.loc[a.index,['side','origin','strict_sample','ra','dec','phot_g_mean_mag','bp_rp','parallax','P1','P2','status','deltaBIC','jointP','converged','conv3']].rename(columns={'status':'old_status','deltaBIC':'old_bic','jointP':'old_P','converged':'old_k2_ok','conv3':'old_k3_ok'}).join(a)
 z['old_flag']=(z.old_status=='ok')&z.old_P.between(10,1500)&(z.old_bic>20)
 z['fit_ok']=z.k2_ok & z.k3_ok & z['rank'].eq(21)
 z['flag']=z.fit_ok & (z.bic>20)
 z['new_screen']=z.flag&~z.old_flag
 z['free_pass']=z.flag & z.free_ok & (z.free_bic>10)&(abs(z.freeP/z.bestP-1)<.05)
 z['joint_pass']=z.flag & (z.rv_status=='fit') & (z.joint_bic>20) & (abs(z.joint_P/z.bestP-1)<.05)
 z['pred_pass']=z.folds_ok.eq(5)&(z.folds_better>=4)&(z.pred_ratio<1)&(z.period_drift<.05)
 z['extra_pass']=z.extra_ok.eq(True)&(z.extra_bic>10)&(abs(z.extra_P/z.bestP-1)<.05)
 z['dyn_pass']=z.survived.gt(0)&z.outer_cycles.ge(5)
 z['family_proxy']=np.where(z.complete_null.eq(True),np.minimum(1,1102*z.deep_p),np.nan)
 z['family_upper95']=np.where(z.complete_null.eq(True),np.minimum(1,1102*beta.ppf(.95,1+z.deep_exceed,z.deep_n-z.deep_exceed)),np.nan)
 z['family_pass']=z.flag & (z.family_proxy<.05)
 z['boundary']=z.k2_boundary|z.k3_boundary
 z['review']=z.free_pass&z.pred_pass&z.extra_pass&z.family_pass&~z.boundary
 z['e_limit']=z.e3.ge(.87999)
 z['period_limit']=np.minimum(z.bestP-10,np.minimum(1500,z.span*.8)-z.bestP)<.01
 z['cycles']=z.span/z.bestP
 z['annual']=abs(1/z.bestP-1/365.25)*z.span<1
 z['near_harmonic']=np.minimum.reduce([abs(1/z.bestP-f/p)*z.span for p in (z.P1,z.P2) for f in (.5,1,2,3,4)])<1
 def catalog(base):
    return pd.concat([pd.read_csv('input/'+base+suffix+'.csv',dtype={'source_id':str}).assign(archive=base+suffix) for suffix in ('','_supp')],ignore_index=True)
 other=catalog('nss_two_body_orbit');mass=catalog('nss_masses')
 assert set(other.source_id)<=set(x.index) and set(mass.source_id)<=set(x.index)
 z['other_nss']='none'
 z['nss_nearby']=False
 matches={}
 for sid,typ,period in other[['source_id','solution_type','period']].itertuples(index=False,name=None):
    if sid not in z.index:continue
    matches.setdefault(sid,[]).append(str(typ)+' '+str(round(period,5)))
    if abs(1/period-1/z.at[sid,'bestP'])*z.at[sid,'span']<1:z.at[sid,'nss_nearby']=True
 for sid,vals in matches.items():z.at[sid,'other_nss']=' | '.join(vals)
 z=z.join(mass.groupby('source_id').m1.agg(['min','max']).rename(columns={'min':'nss_m1_min','max':'nss_m1_max'}))
 db=[pd.read_csv('output/double%d.csv'%i,dtype={'source_id':str}) for i in sides if Path('output/double%d.csv'%i).exists()]
 if db:
    t=pd.concat(db,ignore_index=True).set_index('source_id');assert t.index.is_unique and set(t.index)<=set(z.index)
    z=z.join(t)
    z[['sb2_n','sb2_raw']]=z[['sb2_n','sb2_raw']].fillna(0).astype(int)
 if len(sides)==2:
    assert len(db)==2
    other.to_csv('output/NssTwoBodyOrbit.csv',index=False)
    mass.to_csv('output/NssMasses.csv',index=False)
    profiles=[pd.read_csv('output/long%d.csv'%i,dtype={'source_id':str}) for i in sides]
    pd.concat([d for d in profiles if len(d)],ignore_index=True).to_csv('output/period_profiles.csv',index=False)
 z=z.sort_values(['flag','bic'],ascending=False)
 return z,pd.DataFrame(folds)
def report(z,folds,save=True):
 print('targets',len(z),'AL',z.n.sum(),'RVS',z.nraw.sum(),z.nrv.sum(),'RV fits',z.rv_status.value_counts().to_dict())
 print('flag and previous',pd.crosstab(z.old_flag,z.flag))
 print('convergence',pd.crosstab(z.fit_ok,z.old_status))
 print('dynamics',z.dyn_status.value_counts().to_dict())
 print('injections',z[['rec1','rec2','rec4']].mean().to_dict())
 print(z.loc[z.flag,['strict_sample','free_pass','joint_pass','family_pass','pred_pass','extra_pass','dyn_pass','boundary','review']].groupby(z.new_screen).sum().T)
 cols='old_bic bic free_bic bestP e3 amp joint_bic family_proxy pred_ratio extra_bic survived outer_cycles'.split()
 print(z.loc[z.flag,cols].head(10).round(3).to_string())
 if save:
    assert len(z)==1102 and z.n.sum()==99339 and z.old_flag.sum()==34 and z.nraw.sum()==43056
    assert len(folds.source_id.unique())<=z.folds_ok.count()
    z.to_csv('output/all_systems.csv')
    z[z.flag].to_csv('output/strong_signals.csv')
    z[z.new_screen].to_csv('output/additional_signals.csv')
    z[z.old_flag|z.flag|~z.fit_ok].to_csv('output/comparison.csv')
    folds.to_csv('output/validation_folds.csv',index=False)
if __name__=='__main__':
 sides=tuple(map(int,sys.argv[1:])) or (0,1)
 report(*collect(sides),save=len(sides)==2)
