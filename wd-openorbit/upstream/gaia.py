import os,time,random,requests,json,hashlib,sys,io
from pathlib import Path
import pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor,as_completed
BASE='https://gea.esac.esa.int/tap-server/tap/sync'
cap=400001
def query(file,q,lo=None,hi=None,tries=3,timeout=60):
 if file.exists():
  assert json.loads(file.with_suffix('.json').read_text())['q']==q
  return True
 for j in range(tries):
  t=time.time()
  try:
   r=requests.get(BASE,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=cap),timeout=(15,timeout))
   r.raise_for_status()
   b=r.content
   if not b.startswith(b'source_id') or not b.endswith(b'\n'): raise ValueError(b[:160])
   rows=b.count(b'\n')-1
   if rows in [50000,100000,200000] or rows>=cap:return False
   a=pd.read_csv(io.BytesIO(b),dtype={'source_id':'int64'})
   assert len(a)==rows
   if lo is not None: assert a.source_id.between(lo,hi-1).all()
   for c in a:
    if c not in ['source_id','period','period2','parallax','semi_major_axis','inclination','period_error','semi_major_axis_error','solution_type','ra','dec'] and a[c].dtype.kind in 'fi':a[c]=a[c].astype('f')
   file.with_suffix('.json').write_text(json.dumps(dict(q=q,rows=len(a),sha256=hashlib.sha256(b).hexdigest())))
   a.to_parquet(file,compression='zstd',index=False)
   print(file.name,rows,len(b),round(time.time()-t,1),flush=True)
   return True
  except Exception as e:
   print(file.name,j,round(time.time()-t,1),str(e)[:85],(r.text[-250:] if 'r' in locals() and r.status_code==400 else ''),flush=True)
   if j+1<tries:time.sleep(3+random.random()*3)
 return False
cols='source_id solution_type period period_error eccentricity semi_major_axis semi_major_axis_error parallax parallax_error gof inclination astrometric_n_good_obs_al'
phot='phot_g_mean_mag bp_rp ipd_frac_multi_peak visibility_periods_used phot_bp_mean_flux_over_error phot_rp_mean_flux_over_error phot_g_mean_flux_over_error ag ebpminrp unreliable_g_photometry rv_assumed_sb2 fraction_double_lined rv_renormalised_gof rv_nb_transits radial_velocity_error b'
dr=Path('stage/nss')
tables={'t':'two_body_orbit','m':'multiple_orbits','a':'acceleration_astro'}
def make(k,lo,hi,mode):
 tab='gaiadr4.nss_'+tables[k[0]]+('_supp' if k.endswith('s') else '')
 cc='source_id' if k[0]=='a' else cols+(' period2 period2_error semi_major_axis2 semi_major_axis2_error eccentricity2 inclination2' if k[0]=='m' else '')
 fields=','.join('n.'+s for s in cc.split())
 join=''
 if mode in ['full','sub'] and k[0]!='a':
  fields+=','+','.join('g.'+s for s in phot.split())
  join=' LEFT OUTER JOIN gaiadr4.gaia_source AS g ON n.source_id=g.source_id'
 cond=[] if lo is None else [f'n.source_id>={lo} AND n.source_id<{hi}']
 if mode=='sub':cond+=['n.parallax>=1.94']
 return f'SELECT TOP {cap} {fields} FROM {tab} AS n'+join+(' WHERE '+' AND '.join(cond) if cond else '')
def go(arg):
 k,lo,hi,tag,depth,mode=arg
 f=dr/(mode+'_'+k+tag+'.parquet')
 if list(dr.glob(f.stem+'a*.parquet')) or not query(f,make(k,lo,hi,mode),lo,hi,tries=2,timeout=78):
  if lo is None or depth>3:print('SKIP',f,flush=True);return
  mid=(lo+hi)//2
  for a,b,c in [(lo,mid,'a'),(mid,hi,'b')]:go((k,a,b,tag+c,depth+1,mode))
def jobs(k,mode,n):
 return [(k,i*(24*2**58//n),(i+1)*(24*2**58//n),f'{i:02}',0,mode) for i in range(n)]
if __name__=='__main__':
 with ThreadPoolExecutor(int(sys.argv[1])) as p:
  todo=[(s,None,None,'',0,'full' if not s.startswith('a') else 'ids') for s in ['m','ts','ms','as']]+jobs('t','full',48)
  dr.mkdir(exist_ok=True,parents=True)
  todo+=jobs('a','ids',16)
  list(p.map(go,todo))
