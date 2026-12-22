"""Build catalog host parameters from MD5-verified ApXp mirror extracts, independent of TAP latency."""
from pathlib import Path
import csv,hashlib,argparse,sys,math
import pyarrow.parquet as pq
import numpy as np
import hosts
from fetch import KEYS,D
def cell(k,v):
 if v is None:return ''
 if k in ('source_id','flags_flame'):return str(v)
 return str(np.float32(v)) if math.isfinite(v) else ''
def build(folder):
 rows=list(csv.DictReader((folder/'selection.csv').open()))
 out={}
 for line in (D/'ap_md5.txt').read_text().splitlines():
  md,rel=line.split();path=D/'raw'/Path(rel).name
  assert hashlib.file_digest(path.open('rb'),'md5').hexdigest()==md
  region=path.name.split('_')[1]
  ids=[r['source_id'] for r in rows if r['region']==region]
  assert ids
  tab=pq.read_table(path,columns=KEYS.split(','),filters=[('source_id','in',list(map(int,ids)))])
  m={str(r['source_id']):{k:cell(k,v) for k,v in r.items()} for r in tab.to_pylist()}
  assert len(m)==tab.num_rows and set(m)<=set(ids)
  for s in ids:out[s]=dict(m.get(s,{'source_id':s}),tap_status='ap_xp' if s in m else 'no_ap_xp')
 assert len(out)==len(rows)
 with (D/'mirror.csv').open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=KEYS.split(',')+['tap_status'])
  w.writeheader();w.writerows(out[r['source_id']] for r in rows)
 return out
def cached():
 return {r['source_id']:r for r in csv.DictReader((D/'mirror.csv').open())}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--rebuild',action='store_true');p.add_argument('--field',type=Path,default=D.parent/'field');p.add_argument('--out',type=Path,default=D/'hosts.csv')
 a=p.parse_args()
 if a.rebuild:build(a.field)
 hosts.load_tap=cached
 hosts.report(a.field,a.out)
