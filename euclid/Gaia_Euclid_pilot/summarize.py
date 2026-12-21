import pandas as pd,numpy as np
b=pd.read_csv('targets.csv',dtype={'source_id':str})
m=pd.read_csv('matches.csv',dtype={'source_id':str})
a=m.groupby('source_id')[['ra_pred','dec_pred']].mean()
for name in ['deep_visits','wide_mode','wide_survey20','wide_mode20']:
 try:
  d=pd.read_csv(name+'.csv',dtype={'object_id':str})
  sep=3600*np.hypot((d.right_ascension.values[:,None]-a.ra_pred.values)*np.cos(np.deg2rad(a.dec_pred.values)),d.declination.values[:,None]-a.dec_pred.values)
 except Exception:continue
 d['source_id']=a.index[sep.argmin(1)];d['sep_arcsec']=sep.min(1)
 d.to_csv(name+'_match.csv',index=False)
 print(name,d.groupby('source_id').agg({'flag_vis':['size',lambda x:sum(x==0)],'sep_arcsec':'min'}))
b.query('phot_g_mean_mag>17 and gof<3 and short>0').sort_values('significance',ascending=False).to_csv('pilot20.csv',index=False)
