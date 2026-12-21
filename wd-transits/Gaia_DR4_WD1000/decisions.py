import numpy as np,pandas as pd
from ccdcheck import arr
v=pd.read_csv('vetted.csv',dtype={'source_id':str,'transit_id':str})
p=pd.read_csv('pwd.csv',dtype={'source_id':str})
t=pd.read_csv('targets.csv',dtype={'source_id':str})
f=pd.read_csv('fits.csv',dtype={'source_id':str,'transit_id':str})
d=v.merge(p[['source_id','PWD']]).merge(t[['source_id','comment']]).merge(f,on=['source_id','transit_id'],how='left')
def flag(r):
 if int(r.transit_acq_flags)&4096:return 'trimmed AF window'
 if r.source_id=='1358301480583401728':return 'shared field loss'
 if r.source_id=='6761581964903088256':return 'single event for image review'
 if r.source_id=='5852538324131652736':return 'irregular AF profile and position warning'
 if r.source_id=='1306197930941817984':return 'extended variability'
 if r.source_id in ['4462612140287443840','1688618481786030336']:return 'host with scan-dependent multiple peaks'
 if 'contaminated' in str(r.comment):return 'catalogued contamination'
 if r.g_n_obs<3 or r.af_n<3:return 'sparse CCD support'
 if (np.count_nonzero((np.nan_to_num(arr(r.phot_ccd_proc_flags)[1:10]).astype(int)&16)>0)>=3):return 'substituted calibration'
 if r.af3<3:return 'weak CCD support'
 if r.bp_z< -3 or r.rp_z< -3:return 'opposite colour excursion'
 if r.bp_z>=3 and r.rp_z>=3:return 'review both colours'
 if r.delta>0:return 'AF offset fits as well'
 return 'unresolved single-visit morphology'
d['review']=d.apply(flag,axis=1)
d.to_csv('review.csv',index=False);print(d.review.value_counts())
print(d[d.review.isin(['review both colours','unresolved single-visit morphology'])][['WDJ_Name','depth','g_obs_time','z','bp_z','rp_z','clean','af3','smloss','delta']].round(2).to_string(index=False))
s=pd.read_csv('scores.csv.gz',dtype={'source_id':str,'transit_id':str})
u=s.groupby('source_id').agg(usable=('z','size'),triggers=('hit','sum'),max_loss=('depth','max'),max_score=('z','max'))
j=t.merge(p[['source_id','PWD']]).merge(pd.read_csv('gaia.csv',dtype={'source_id':str})).merge(u,on='source_id',how='left')
j.to_csv('ledger.csv',index=False)
print('pwd',sum(d.PWD>=.90),'trimmed',sum(s.transit_acq_flags&4096!=0), 'stars',len(j),'single',sum(j.triggers==1),'high-prob hits',sum((j.triggers>0)&(j.PWD>=.90)))
