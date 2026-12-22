"""Validate ApXp field extracts against ESA source-by-source TAP results without using NSS."""
from fetch import D,collect,snapshot,KEYS
from fill import job
import json,csv,gzip,sys,time
import concurrent.futures as cf
import numpy as np
F=D.parent/'field'
def read(p):return list(csv.DictReader(p.open()))
def events():
 if '--live' in sys.argv:
  todo=set(i['region'] for i in read(F/'files.csv'))
  while todo:
   for k in sorted(todo):
    p=F/'parts'/(k+'.done')
    if p.exists():
     with gzip.open(p) as f: rows=json.load(f)[-1]
     yield [r['source_id'] for r in rows]
     todo.remove(k)
   if todo:time.sleep(2)
  while not (D/'mirror.csv').exists():time.sleep(1)
 else:
  rows=read(D/'mirror.csv')
  for k in dict.fromkeys(r['region'] for r in read(F/'selection.csv')):
   yield [r['source_id'] for r in read(F/'selection.csv') if r['region']==k]
def fetch():
 (D/'tap').mkdir(exist_ok=True)
 with cf.ThreadPoolExecutor(2) as pool:
  futures=[]
  for zone in events():
   for i in range(0,len(zone),800):
    futures.append(pool.submit(job,zone[i:i+800]))
  for f in futures:f.result()
def verify():
 q,done=collect();rows=read(D/'mirror.csv')
 ids=[r['source_id'] for r in rows]
 assert set(ids)==done and set(q)<=done
 assert set(q)=={r['source_id'] for r in rows if r['tap_status']=='ap_xp'}
 for r in rows:
  if r['tap_status']!='ap_xp':continue
  b=q[r['source_id']]
  for key in KEYS.split(',')[1:]:
   if r[key]==b[key]:continue
   assert key!='flags_flame' and np.float32(r[key])==np.float32(b[key]),(r['source_id'],key,r[key],b[key])
 report=dict(n_stars=len(rows),n_ap_xp=len(q),n_mass=sum(bool(r['mass_flame']) for r in q.values()),matching_float32=True,n_replies=len(list((D/'tap').glob('*.csv'))))
 print(report)
 if '--write' in sys.argv:
  snapshot(ids);(D/'crosscheck.json').write_text(json.dumps(report,indent=2)+'\n')
 else:assert json.loads((D/'crosscheck.json').read_text())==report
if __name__=='__main__':
 if '--download' in sys.argv:fetch()
 verify()
