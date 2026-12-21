from catalog import *
g=pd.read_csv('result/targets.csv');v=pd.read_csv('result/observations.csv').query('ok').copy()
v['fwhm']=v.instrument_name.map({'ACS/WFC':90,'ACS/HRC':70,'WFC3/UVIS':80,'WFC3/IR':150,'WFPC2/PC':120,'WFPC2/WFC':120,'NICMOS/NIC1':125,'NICMOS/NIC2':160,'NICMOS/NIC3':230,'NIRCAM/IMAGE':50,'NIRISS/IMAGE':90,'MIRI/IMAGE':350})
w=(v.em_min+v.em_max)*5e5
for inst,k,mini in [('NIRCAM/IMAGE',33,35),('MIRI/IMAGE',33,200),('NIRISS/IMAGE',33,85)]:
 idx=(v.instrument_name==inst)&w.notna()
 v.loc[idx,'fwhm']=(w[idx]*k).clip(lower=mini)
v=v.merge(g[['source_id','parallax','snr','acc','rho_max_01','phot_g_mean_mag','span_days','n_obs','significance','ra','dec','M','A']],on='source_id')
r=read('r');c=read('c').drop_duplicates('source_id').set_index('source_id')
r=pd.concat([r,r.rename(columns={'source_id':'source_id_secondary','source_id_secondary':'source_id'})],ignore_index=True).rename(columns={'source_id_secondary':'other_id','parallax':'pair_plx','position_angle':'catalog_pa'})
p=v.merge(r,on='source_id')
for idx,key in enumerate(['source_id','other_id']):
 for col in c.columns:p[str(idx)+col]=p[key].map(c[col])
t=(p.t_min-57936.375)/365.25
dx=((p['1ra']-p['0ra']+180)%360-180)*3.6e6*np.cos(np.deg2rad(p.dec))+(p['1pmra']-p['0pmra'])*t
dy=(p['1dec']-p['0dec'])*3.6e6+(p['1pmdec']-p['0pmdec'])*t
p['rho_epoch']=np.hypot(dx,dy);p['pa_epoch']=np.rad2deg(np.arctan2(dx,dy))%360
p['deltaG']=(p['1phot_g_mean_mag']-p['0phot_g_mean_mag']).abs()
p['plx_z']=(p['0parallax']-p['1parallax']).abs()/np.sqrt(p['0parallax_error']**2+p['1parallax_error']**2+.1**2)
p['dpm']=np.hypot(p['1pmra']-p['0pmra'],p['1pmdec']-p['0pmdec'])
p['v_tan_kms']=4.74047*p.dpm/p.parallax
p['s_au']=p.separation/p.parallax
p['Mmin']=p.acc*p.separation**2/(4*np.pi**2*p.parallax**3)
p['ratio']=p.rho_epoch/p.fwhm
p['both_inside']=(p.edge_arcsec>1+p.rho_epoch/1000)
p['pass']=p.both_inside&(p.ratio>=2)&(p.deltaG<=4)&(p.plx_z<=3)&(p.snr>=5)&(p.v_tan_kms<42.12*np.sqrt(3/p.s_au))
p['strong']=p['pass']&(p.Mmin<2)&(p.separation<=3000)&(p.n_obs>=2)
p=p.sort_values(['strong','pass','ratio'],ascending=False)
save(p.drop_duplicates(['source_id','other_id','mission']),'pairs')
for k in ['both_inside','pass','strong']:
 z=p[p[k]];print(k,show(z),len(set(zip(np.minimum(z.source_id,z.other_id),np.maximum(z.source_id,z.other_id)))))
# orbit solutions
m=pd.read_csv('result/multiple.csv');a=v.merge(m.drop(columns=[col for col in m if col in v and col!='source_id']),on='source_id')
lst=[]
for k in ['','2']:
 q=a[a['semi_major_axis'+k].notna()].copy()
 if not len(q):continue
 P=q['period'+k];e=q['eccentricity'+k];t=q.t_min-57936.375-q['t_periastron'+k]
 M=(2*np.pi*t/P+np.pi)%(2*np.pi)-np.pi
 E=M+0.85*e*np.sign(M)
 for _ in range(14):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 X=np.cos(E)-e;Y=np.sin(E)*np.sqrt(1-e**2)
 A,B,F,G=[q[l+'_thiele_innes'+k] for l in 'abfg']
 q['rho_ph']=np.hypot(A*X+F*Y,B*X+G*Y)
 q['orbit_no']=k or '1'
 q['phase_drift_cycles']=abs(t*q['period'+k+'_error']/P**2)
 q['amp_snr']=q['semi_major_axis'+k]/q['semi_major_axis'+k+'_error']
 for mass in [.3,1,2]:
  q['rho_total_'+str(mass)]=q.rho_ph/q['semi_major_axis'+k]*q.parallax*(mass*(P/365.25)**2)**(1/3)
 q['ratio']=q.rho_total_1/q.fwhm
 q['scale_ok']=(q['semi_major_axis'+k] < q.parallax*(P/365.25)**(2/3))
 q['pass']=q.scale_ok&(q.ratio>=1)&(q.snr>=5)&(q.amp_snr>3)&(q.phase_drift_cycles<.1)
 lst.append(q)
q=pd.concat(lst).sort_values(['pass','ratio'],ascending=False).drop_duplicates(['source_id','mission','orbit_no'])
save(q,'orbit_search');print('orbit',show(q[q['pass']]))
# acceleration screen
s=v[(v.snr>=10)&(v.acc>0)&(v.significance>=5)&(v.n_obs>=2)].copy()
s['rho_face_003']=s.rho_max_01*np.sqrt(.3)
s['ratio']=s.rho_face_003/s.fwhm
s=s.sort_values('ratio',ascending=False).drop_duplicates(['source_id','mission'])
s['known_pair']=s.source_id.isin(p.source_id)
s['pass']=(s.ratio>=2)&(s.phot_g_mean_mag.between(10,18.5))&~s.known_pair
save(s,'acc_search');print('acc',show(s[s['pass']]))
for x in [p[p.strong],q[q['pass']],s[s['pass']]]:
 print(x.drop_duplicates('source_id').head(6)[['source_id','parallax','phot_g_mean_mag','obs_id','instrument_name','ratio','span_days']].to_string(index=False))
