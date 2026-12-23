import requests,time,hashlib,io,json,xml.etree.ElementTree as E
from urllib.parse import urljoin
import pandas as pd
from pathlib import Path
def run(q,file,maxrec=400001,tries=3):
 f=Path(file)
 if f.exists() and f.with_suffix('.json').exists() and json.loads(f.with_suffix('.json').read_text())['query']==q:return True
 for attempt in range(tries):
  start=time.monotonic()
  try:
   u='https://gaia.aip.de/tap/async'
   r=requests.post(u,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=maxrec,PHASE='RUN'),timeout=65,allow_redirects=False)
   r.raise_for_status(); job=urljoin(u,r.headers['Location'])
   for j in range(75):
    time.sleep(4 if j<4 else 9)
    r=requests.get(job,timeout=50)
    if not r.ok:continue
    xml=E.fromstring(r.content)
    status=xml.findtext('{*}phase')
    if status=='COMPLETED':break
    if status in ('ERROR','ABORTED'):
     print(file,status,xml.findtext('.//{*}message'),flush=True)
     return False
    if j in (2,7,14,22,32,42,52):print(file,status,int(time.monotonic()-start),flush=True)
   else:raise TimeoutError(status)
   r=requests.get(job.rstrip('/')+'/results/parquet',timeout=125)
   r.raise_for_status()
   d=pd.read_parquet(io.BytesIO(r.content))
   assert len(d)<maxrec and len(d) not in (10000,50000,100000,200000) and d.source_id.dtype.kind in 'iu'
   d.to_parquet(f,compression='zstd',index=False)
   f.with_suffix('.json').write_text(json.dumps(dict(query=q,sha256=hashlib.sha256(r.content).hexdigest(),rows=len(d))))
   print(file,len(d),len(r.content),int(time.monotonic()-start),flush=True)
   return True
  except Exception as e:
   print(file,str(e)[:100],flush=True)
   time.sleep(3)
 return False
def summary(i,n=24):
 l=24*2**58*i//n; h=24*2**58*(i+1)//n-1
 suff='_supp' if i==-1 else ''
 cond=f'AND a.source_id BETWEEN {l} AND {h} AND b.source_id BETWEEN {l} AND {h}' if i!=-1 else ''
 q=f"""SELECT TOP 400001 b.source_id, COUNT(*) AS nv, MIN(b.obs_time_rv) AS tmin, MAX(b.obs_time_rv) AS tmax, AVG(b.radial_velocity_error) AS mean_sig, MIN(b.radial_velocity) AS rvmin, MAX(b.radial_velocity) AS rvmax FROM gaiadr4.nss_acceleration_astro{suff} AS a JOIN gaiadr4.rvs_epoch_parameters_single AS b ON a.source_id=b.source_id WHERE b.rv_validity_flag='true' AND b.radial_velocity_error>0 AND b.radial_velocity IS NOT NULL AND b.obs_time_rv IS NOT NULL {cond} GROUP BY b.source_id"""
 return run(q,'valid/s%d.%d.parquet'%(i,n))
if __name__=='__main__':
 import concurrent.futures as cf
 Path('valid').mkdir(exist_ok=True)
 with cf.ThreadPoolExecutor(2) as e:list(e.map(summary,[0,-1]))
