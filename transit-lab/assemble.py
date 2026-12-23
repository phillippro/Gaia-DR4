"""Merge published signals, retaining the original evidence for duplicate and status checks."""
from pathlib import Path
import numpy as np,pandas as pd
Path('data').mkdir(exist_ok=True)
def read(f):return pd.read_csv('src/'+f+'.csv',dtype={'source_id':str,'ctoi':str,'CTOI':str,'toi':str})
def clean(s):return str(s) if pd.notna(s) else ''
def bits(*s):return ' | '.join(dict.fromkeys(str(x) for x in s if x and pd.notna(x)))
out=[];links=[]
def entry(host,source,T,W,dep,T2=np.nan,err=np.nan,err2=np.nan,quality='',flag='',ref='',reason='',group='search',**kwargs):
 i=1+sum(a['host']==host for a in out)
 key=host.replace(' ','')+'-'+str(i).zfill(2)
 out.append(dict(signal=key,host=host,mission='TESS' if host.startswith('TIC') else 'Kepler',kind='duo' if pd.notna(T2) else 'mono',pool=group,source=source,t1_bjd=T,t2_bjd=T2,spacing_d=T2-T,t1_err_d=err,t2_err_d=err2,duration_h=W,depth_ppt=dep,epoch_note=quality,flags=flag,other_id=ref,reason=reason,**kwargs))
def decision(o,reason,group='review'):
 if group=='control' or o['pool']=='search':o['pool']=group
 o['reason']=bits(o['reason'],reason)
def match(k,t,w,ref):
 hits=[o for o in out if o['host']==k and min(abs(t-o['t1_bjd']),abs(t-o['t2_bjd']))*24<=max(w,o['duration_h'])/2]
 if hits:
  assert len(hits)==1
  o=hits[0];o['source']=bits(o['source'],ref)
  links.append(dict(signal=o['signal'],matched_source=ref,comparison_t=t,offset_minutes=round(1440*min(abs(t-o['t1_bjd']),abs(t-o['t2_bjd'])),3)))
  return o
ch=read('base/kepler');km=read('km/km19');km=km[km.kind!='triple'].set_index('kic')
controls={7906827:'Kepler-1708 b',8800954:'Kepler-421 b',12356617:'Kepler-1704 b',7204722:'EB control',7363829:'KOI-1356 stellar companion',7770569:'stellar-scale orbit',9408440:'likely binary',7540808:'likely stellar partial repeats'}
controls.update(read('km/nea_checks').set_index('kic').pl_name.to_dict())
special={3230491:'centroid',10058021:'centroid',9409599:'stellar size',10190048:'possible binary',8508736:'stellar size',9214713:'archived false positive',8636333:'Wang 2015 pair vs KM19 mono',8426957:'binary check',9822143:'possible BD'}
fit=read('base/timing_models').drop_duplicates(['kic','event'])
for r in ch.itertuples():
 k=r.kic;t1=r.t1_bkjd+2454833;t2=r.t2_bkjd+2454833;w=r.dur1_h;err=err2=np.nan
 src='CV9-T'+str(r.table);fl=clean(r.flags);note='catalog proxy'
 if k==7204722:fl='Q14 and Q15 verified | depth mismatch | large radius'
 if k in km.index:
  m=km.loc[k];src=bits(src,'KM19');fl=bits(fl,clean(m['flags']))
  test=[m.t0_BKJD]
  if m.kind=='duo':test+=[m.t0_BKJD+m.P_duo_d*m.ncycles]
  dt=min(abs(a-b) for a in test for b in [r.t1_bkjd,r.t2_bkjd] if pd.notna(b))
  assert dt<w/48
  links.append(dict(signal='KIC'+str(k)+'-01',matched_source='KM19',comparison_t=2454833+m.t0_BKJD,offset_minutes=round(1440*dt,3)))
  if r.kind=='mono' and m.kind=='duo':
   t1=m.t0_BKJD+2454833;t2=t1+m.P_duo_d*m.ncycles;err=max(m.t0_lo_d,m.t0_hi_d);note='KM19 model T1,T2; CV9 mono shape'
 if k in set(fit.kic):
  a,b=fit[fit.kic==k].sort_values('event').itertuples()
  t1,t2,err,err2=a.t_bkjd+2454833,b.t_bkjd+2454833,a.formal_d,b.formal_d;note='Kepler refit times; CV9 shape'
 entry('KIC '+str(k),src,t1,w,r.depth_ppm/1000,t2,err,err2,note,fl)
for r in read('km/candidates').itertuples():
 m=km.loc[r.kic]
 entry(f'KIC {r.kic}','KM19',r.t1_bjd,r.duration_h,r.depth_ppt,r.t2_bjd,max(m.t0_lo_d,m.t0_hi_d),quality='model T1; paired T2 derived; shape from plot',flag=bits('approx_shape',clean(m['flags'])))
for o in out:
 k=int(o['host'].split()[1])
 if k in controls:decision(o,controls[k],'control')
 if k in special:decision(o,special[k])
 if 'photometric_binary' in o['flags']:decision(o,'photometric binary flag')
for k,v in read('base/additional/input').groupby('kic'):
 r=v.iloc[0];t2=v.iloc[1].t_m+2454833 if len(v)>1 else np.nan
 entry(f'KIC {k}','CV9-T11' if len(v)==1 else 'CV9-rejected',2454833+r.t_m,r.d_hours,r.depth_ppm_proxy/1000,t2,quality='catalog proxy',reason={'EBg':'EB flag','EBf':'EB flag','EB':'EB flag','INe':'coincidence veto','rejected_duo':'rejected pair, known triple'}[r.group],group='veto')
cp=read('haw/known_controls').set_index('tic')
h=read('haw/hawthorn_detail')
for r in h.itertuples():
 k=r.tic
 entry(f'TIC {k}','H24',2457000+r.t1_btjd,r.duration_h,(r.depth1_ppt+r.depth2_ppt)/2,2457000+r.t2_btjd,quality='A2 pair; mean depth',flag='DR3_NSS' if r.nss_h24 else '',ref=clean(r.designation),h24_pmin_d=r.pmin_h24_d,h24_alias_n=r.n_alias_h24)
 if k in cp.index:decision(out[-1],cp.at[k,'name']+' '+cp.at[k,'status'],'control')
 elif r.nss_h24:decision(out[-1],'DR3 NSS check')
s=read('base/salinas/candidates')
for r in s[s.table!=6].iterrows():
 r=r[1];ref='S26-T'+str(r['table'])+clean(r.label);host=f'TIC {r.tic}'
 if match(host,r.t0_bjd_tdb,r.duration_h,ref):continue
 entry(host,ref,r.t0_bjd_tdb,r.duration_h,r.depth_ppm/1000,err=r.t0_err_d,quality='BTJD assumed',flag='separate signals' if r['table']==7 else '')
m=read('ctoi/mcbee').set_index('CTOI')
for r in read('ctoi/ctoi_audit').query('exclude!=exclude').itertuples():
 host=f'TIC {r.tic}';o=match(host,r.t1_bjd,r.duration_h,'CTOI')
 if o is None:
  entry(host,'CTOI',r.t1_bjd,r.duration_h,r.depth_ppt,err=r.t1_err_d if r.t1_err_d>0 else np.nan,quality='submitted BJD; verify scale')
  o=out[-1]
 o['other_id']=bits(o['other_id'] if o['other_id']!='CTOI' else '','CTOI '+r.ctoi,'TOI-'+r.toi if pd.notna(r.toi) else '')
 b=m.loc[r.ctoi];o['mcbee_class']=b.mcbee_class
 if b.mcbee_class not in ('single','unchecked'):decision(o,'McBee '+b.mcbee_class,'control' if 'EB' in b.mcbee_class else 'review')
 if b.gaia_binary_flag==True or 'off-target' in clean(b.image_source):decision(o,'check EB or centroid')
 if r.tic in [159614322,229055790]:
  t=2458703.8277 if r.tic==159614322 else r.t1_bjd
  delta=719.7208 if r.tic==159614322 else 1838.9452
  o.update(kind='duo',t1_bjd=t,t2_bjd=t+delta,spacing_d=delta,source=bits(o['source'],'M26'),epoch_note='model pair from McBee interval',t1_err_d=.0041 if r.tic==159614322 else o['t1_err_d'])
  if r.tic==159614322:decision(o,'partial third transit','control')
  else:o.update(pool='search',reason='',flags=bits(o['flags'],'38 published aliases; check exact timing'))
sal_controls={347472067:'four TESS events',229155120:'TOI-7874.01 repeat',454039549:'TOI-7743.01 repeat',317132251:'TOI-7717.01 ephemeris',269130683:'TOI-7263.01 ephemeris',158933249:'Kepler-953 b',56815340:'HD 106315 c',279727635:'multiple TESS events',278991817:'multiple TESS events',141423461:'multiple TESS events',89185616:'SB1 repeat',325017283:'possible SB1 repeat',387294453:'stellar orbit association'}
toa=read('haw/cross_toi')
for o in out:
 if o['mission']!='TESS':continue
 k=int(o['host'].split()[1])
 if k in sal_controls:decision(o,sal_controls[k],'control')
 for x in toa[toa.tid==k].itertuples():
  if x.pl_orbper>0 and x.pl_orbper<.95*o['spacing_d'] and max(abs((t-x.pl_tranmid+x.pl_orbper/2)%x.pl_orbper-x.pl_orbper/2) for t in [o['t1_bjd'],o['t2_bjd']])<o['duration_h']/48 and o['pool']=='search':
   decision(o,'shorter TOI ephemeris '+x.toi)
  if x.tfopwg_disp=='APC' and o['pool']=='search':decision(o,'APC host; check signal')
# Explicit historical pair exercise with a withheld third TESS event
q=read('base/tess/toi1895_TESS')
entry('TIC 384159646','TESS-S12+39',q.Tmid[0],q.T14_h[:2].mean(),q.depth_ppt[:2].mean(),q.Tmid[1],q.mid_err_min[0]/1440,q.mid_err_min[1]/1440,'measured pair','third event held out','TOI-1895.01','third observed event','control')
df=pd.DataFrame(out);h=read('hosts');df=df.merge(h,on='host',how='left',validate='m:1')
assert df.method.notna().all()
df['gaia_dr4']='Gaia DR4 '+df.source_id
df=df.drop(columns='source_id')
df['host_signals']=df.groupby('host').signal.transform('size')
for i,o in df.iterrows():
 if o.match_status=='hold' and o.pool=='search':df.at[i,'pool']='review';df.at[i,'reason']=bits(o.reason,'check host')
 if o.host_signals>1:df.at[i,'flags']=bits(o['flags'],'do not pair automatically')
for key,nd in [('ra_deg',8),('dec_deg',8),('G_mag',4),('ruwe',3),('sep_as',4),('spacing_d',8),('t1_bjd',8),('t2_bjd',8),('depth_ppt',5),('duration_h',5)]:df[key]=df[key].round(nd)
assert df.signal.is_unique and (df.depth_ppt>0).all() and (df.duration_h>0).all() and df.t1_bjd.notna().all()
assert (df.query("kind=='duo'").spacing_d>0).all()
print(pd.crosstab(df.pool,[df.mission,df.kind],margins=True))
print('signals,hosts,Gaia,links',len(df),df.host.nunique(),df.gaia_dr4.nunique(),len(links))
print(df[df.host_signals>1][['host','source','t1_bjd']].to_string(index=False))
df.to_csv('data/signals.csv',index=False);pd.DataFrame(links).to_csv('data/overlaps.csv',index=False)
