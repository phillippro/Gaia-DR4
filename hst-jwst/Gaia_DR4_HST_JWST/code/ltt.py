from geom import *
g=pd.read_csv('result/LTT1445.csv')
t=pd.read_csv('result/targets.csv').query('source_id==5153091836072107136').iloc[0]
v=pd.read_csv('result/observations.csv').query('source_id==5153091836072107136 and ok').copy()
for row in g.itertuples():
 if row.source_id==5153091836072107136:continue
 dx=(row.ra-t.ra)*3600000*np.cos(np.deg2rad(t.dec));dy=(row.dec-t.dec)*3600000
 ang=np.rad2deg(np.arctan2(dx,dy)-np.arctan2(t.acceleration_ra,t.acceleration_dec))
 print(row.source_id,np.hypot(dx,dy),ang)
 dt=(v.t_min-57936.375)/365.25
 rho=np.hypot(dx+(row.pmra-t.pmra)*dt,dy+(row.pmdec-t.pmdec)*dt)
 v[str(row.source_id)]=rho
 v['safe'+str(row.source_id)]=v.edge_arcsec>rho/1000+1
v['safe_both']=v.filter(regex='^safe').all(axis=1)
print(v.groupby('instrument_name').safe_both.agg(['size','sum']))
v.to_csv('result/LTT1445_frames.csv',index=False)
