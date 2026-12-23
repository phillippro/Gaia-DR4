import time,requests,threading,sys,os
from getal import jobs,parse
from pathlib import Path
import concurrent.futures as cf
def go(pair):
 key,vals=pair
 path=Path('astro/'+key+'.vot')
 if path.exists() or Path('esa/'+key+'.csv.gz').exists():return
 fn=Path('astro/'+key+'.url')
 s=requests.Session()
 for a in range(4):
  try:
   if not fn.exists():
    ids=','.join(map(str,vals))
    r=s.post('https://gaia.aip.de/tap/async',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f'SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ({ids})',MAXREC=400001,PHASE='RUN'),timeout=100)
    r.raise_for_status();u=r.url
    for _ in range(50):
     if parse(r.content,'phase')=='COMPLETED':break
     time.sleep(4);r=s.get(u,timeout=70)
    assert parse(r.content,'phase')=='COMPLETED'
    r=s.post('https://gaia.aip.de/uws/data-delivery',data={'job_id':parse(r.content,'jobId'),'table_name':'epoch_astrometry','PHASE':'RUN'},timeout=120)
    r.raise_for_status()
    fn.write_text(r.url)
   u=fn.read_text()
   for j in range(150):
    r=s.get(u+'/phase',timeout=60);r.raise_for_status()
    phase=r.text.strip()
    if j%6==0 or phase=='COMPLETED':print(key,phase[:55],time.ctime(),flush=True)
    if phase=='COMPLETED':break
    if phase in ['ERROR','ABORTED']:fn.unlink();raise RuntimeError(phase)
    time.sleep(7)
   if phase!='COMPLETED':return
   r=s.get(u+'/results/result',timeout=250)
   print(key,r.status_code,len(r.content),r.headers.get('accept-ranges'),time.ctime(),flush=True)
   if b'</VOTABLE>' not in r.content[-200:]:
    print(key,'short',r.headers,r.content[:50],flush=True);return
   path.with_suffix('.part').write_bytes(r.content);os.replace(path.with_suffix('.part'),path)
   return
  except Exception as e:print(key,'error',repr(e)[:200],flush=True);time.sleep(6*(a+1))
if __name__=='__main__':
 lo,hi,n=map(int,sys.argv[1:])
 with cf.ThreadPoolExecutor(n) as pool:list(pool.map(go,jobs()[lo:hi][::-1]))
