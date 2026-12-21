import pandas as pd,numpy as np,glob
g=pd.read_csv('result/targets.csv')
m=pd.concat([pd.read_csv(f) for f in glob.glob('meta/*.csv')]).drop_duplicates('obs_id')
s=[]
for name in ['pairs','acc_search','orbit_search']:
 d=pd.read_csv('result/'+name+'.csv',dtype={'other_id':str})
 d=d[d['pass']].copy()
 d['group']=name
 if name=='pairs':
  d['group']=np.where(d.strong,'1_pair','4_control')
  d=d.merge(g[['source_id','acceleration_ra','acceleration_dec']],on='source_id')
  ang=np.rad2deg(np.arctan2(d['1ra'].sub(d['0ra'])*np.cos(np.deg2rad(d.dec)),d['1dec']-d['0dec']))
  d['angle_diff_deg']=abs((ang-np.rad2deg(np.arctan2(d.acceleration_ra,d.acceleration_dec))+180)%360-180)
  d.loc[d.strong & (d.angle_diff_deg>15),'group']='5_misaligned'
  print(d[d.strong][['source_id','angle_diff_deg']])
 else:d['group']='2_acceleration' if name=='acc_search' else '3_orbit_saturation'
 s.append(d)
d=pd.concat(s,ignore_index=True).merge(m[['obs_id','target_name']],on='obs_id',how='left')
d=d.merge(g[['source_id','h_n_obs','j_n_obs','pmra','pmdec']].rename(columns={'pmra':'mux','pmdec':'muy'}),on='source_id',how='left').merge(pd.read_csv('result/rv.csv')[['source_id','radial_velocity']],on='source_id',how='left')
d['perspective_scale']=2.04542e-9*np.hypot(d.mux,d.muy)*d.parallax*d.radial_velocity.abs()
d['year_span']=d.span_days/365.25
d['both']=d.h_n_obs.notna()&d.j_n_obs.notna()
d=d.sort_values(['group','both','year_span','ratio'],ascending=[True,False,False,False])
cols='group source_id other_id mission obs_id target_name instrument_name t_min t_exptime ra dec parallax phot_g_mean_mag acc perspective_scale radial_velocity separation deltaG Mmin angle_diff_deg rho_epoch rho_face_003 rho_total_1 fwhm ratio year_span h_n_obs j_n_obs'.split()
d[cols].to_csv('result/Gaia_HST_JWST_priority.csv',index=False,float_format='%.9g')
print(len(d),d.source_id.nunique(),d.target_name.isna().sum())
print(d.query("group=='2_acceleration'").drop_duplicates('source_id')[['source_id','target_name','year_span','phot_g_mean_mag','perspective_scale','acc']].head(10))
g[g.n_obs>0].sort_values('span_days',ascending=False).to_csv('result/Gaia_HST_JWST_candidates.csv',index=False)
print(g.query('n_obs>0 and h_n_obs>0 and j_n_obs>0').span_days.describe())
