from pathlib import Path
import requests,time,concurrent.futures as cf,xml.etree.ElementTree as ET,os
import pandas as pd
def parse(doc,k):
 a=ET.fromstring(doc).find('{*}'+k);return a.text if a is not None else None
def run(z):
 key,vals=z
 path=Path(f'astro/{key}.vot')
 if path.exists():return
 for attempt in range(4):
  try:
   ids=','.join(map(str,vals))
   s=requests.Session()
   q=f'SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ({ids})'
   u='https://gaia.aip.de/tap/async'
   r=s.post(u,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=400001,PHASE='RUN'),timeout=65)
   for k in range(2):
    r.raise_for_status()
    loc=r.url
    for _ in range(40):
     tag=parse(r.content,'phase')
     if tag=='COMPLETED':break
     if tag in ['ERROR','ABORTED']:raise RuntimeError(r.content[-450:])
     time.sleep(2);r=s.get(loc,timeout=90)
    if k==0:
     job=parse(r.content,'jobId')
     r=s.post('https://gaia.aip.de/uws/data-delivery',data={'job_id':job,'table_name':'epoch_astrometry','PHASE':'RUN'},timeout=120)
    else:
     r=s.get(loc.rstrip('/')+'/results/result',timeout=180)
     r.raise_for_status()
     print(key,r.status_code,len(r.content),time.ctime(),flush=True)
     assert b'VOTABLE' in r.content[:1200] and b'</VOTABLE>' in r.content[-200:]
     path.with_suffix(".new").write_bytes(r.content);os.replace(path.with_suffix(".new"),path)
   return
  except Exception as e:print(key,attempt,repr(e)[:500],flush=True);time.sleep(6)
def jobs():
 p=pd.read_csv('parent.csv');s=p.source_id.to_numpy();return [(f'a{k//100:03d}',list(s[k:k+100])) for k in range(0,len(s),100)]
if __name__=='__main__':
 Path('astro').mkdir(exist_ok=True)
 import sys
 start,end,n=map(int,sys.argv[1:])
 with cf.ThreadPoolExecutor(n) as ex:list(ex.map(run,jobs()[start:end]))

