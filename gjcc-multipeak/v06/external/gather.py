"""Select and reduce complete G<16 records from verified sectors, then release each local copy."""
from pathlib import Path
import os,sys,hashlib,gzip,csv,json,time,shutil
D=Path(__file__).resolve().parent
F=D/'field';H=D/'host';PARTS=F/'parts'
sys.path[:0]=[str(F),str(H)]
from areas import draw,read,TABLE
from roster import data,local,roster,write,dump
from reduce import reduce
from from_mirror import cell,KEYS
import hosts
import pyarrow as pa
import pyarrow.parquet as pq
pa.set_cpu_count(1);pa.set_io_thread_count(1)
def process(zone):
 group=data(zone);checks=[]
 for item in group:
  path=local(item)
  with path.open('rb') as fp:md=hashlib.file_digest(fp,'md5').hexdigest()
  assert md==item['expected_md5']
  checks.append(dict(**item,actual_md5=md,nbytes=path.stat().st_size))
 meta,rows=roster(zone)
 sub={str(r['source_id']):r for r in rows}
 stars=reduce(zone,sub)
 assert list(stars)==list(sub)
 mass=pq.read_table(local(group[2]),columns=KEYS.split(','),filters=[('source_id','in',list(map(int,sub)))],use_threads=False)
 m={str(r['source_id']):{k:cell(k,v) for k,v in r.items()} for r in mass.to_pylist()}
 assert set(m)<=set(sub) and len(m)==mass.num_rows
 ap=[dict(m.get(s,{k:(s if k=='source_id' else '') for k in KEYS.split(',')}),tap_status='ap_xp' if s in m else 'no_ap_xp') for s in sub]
 with gzip.GzipFile(str(PARTS/f'{zone}.temp'),'wb',compresslevel=1,mtime=0) as out:out.write(json.dumps([checks,meta,rows,stars,ap],allow_nan=False).encode())
 (PARTS/f'{zone}.temp').replace(PARTS/f'{zone}.done')
 print('Ready',zone,len(rows),len(mass),flush=True)
 if '--release' in sys.argv:
  for item in group:local(item).unlink()
def main():
 PARTS.mkdir(exist_ok=True)
 zones=draw()
 for zone in zones[::-1] if '--reverse' in sys.argv else zones:
  while not (PARTS/f'{zone}.done').exists():
   if all(local(r).exists() for r in data(zone)):
    process(zone);break
   time.sleep(.7)
 if '--reverse' not in sys.argv:merge()
def merge():
 stars={};checks=[];meta={};rows=[];ap=[]
 for zone in draw():
  with gzip.open(PARTS/f'{zone}.done') as f:c,m,r,s,a=json.load(f)
  checks.extend(c);meta[zone]=m;rows+=r;stars.update(s);ap+=a
 assert len(rows)==len(stars)==len(ap)
 assert list(stars)==[str(z['source_id']) for z in rows]==[z['source_id'] for z in ap]
 write(F/'verified.csv',checks)
 write(F/'selection.csv',rows);write(F/'status.csv',[r['summary'] for r in stars.values()])
 dump(F/'regions.json',meta)
 write(H/'mirror.csv',ap)
 hosts.load_tap=lambda:{s['source_id']:s for s in ap}
 hosts.report(F,H/'hosts.csv')
 with (F/'SB.tmp').open('wb') as f:
  with gzip.GzipFile(filename='',mode='wb',fileobj=f,compresslevel=3,mtime=0) as h:h.write(json.dumps(stars,allow_nan=False).encode())
 (F/'SB.tmp').replace(F/'SB.json.gz')
 print('Combined',len(stars),flush=True)
if __name__=='__main__':main()
