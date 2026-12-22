"""Recheck online Gaia Archive responses against verified ApXp shards at Flatiron."""
from pathlib import Path
import csv,hashlib,argparse,urllib.request,shutil,json,math
import concurrent.futures as cf
from fetch import KEYS,collect,D
import pyarrow.parquet as pq
import numpy as np
BASE='https://users.flatironinstitute.org/~gaia/dr4/Astrophysical_parameters/ApXp/'
def fetch(line):
 sha,rel=line.split();url=BASE+rel.lstrip('./');path=D/'raw'/Path(rel).name
 if not path.exists():
  for attempt in range(3):
   try:
    with urllib.request.urlopen(url,timeout=240) as fp,path.with_suffix('.part').open('wb') as f:shutil.copyfileobj(fp,f,length=1024*1024)
    assert hashlib.file_digest(path.with_suffix('.part').open('rb'),'md5').hexdigest()==sha
    path.with_suffix('.part').replace(path)
    break
   except Exception as exc:print('retry',path,attempt,exc,flush=True)
 assert hashlib.file_digest(path.open('rb'),'md5').hexdigest()==sha
 print('ready',path.name,flush=True)
 return path
def main(download):
 lines=(D/'ap_md5.txt').read_text().splitlines()
 (D/'raw').mkdir(exist_ok=True)
 with cf.ThreadPoolExecutor(3) as p:paths=list(p.map(fetch,lines))
 if download:return
 rows=list(csv.DictReader((D.parent/'field'/'selection.csv').open()))
 tap,done=collect();cmp=[]
 for path in paths:
  region=path.name.split('_')[1]
  ids={r['source_id'] for r in rows if r['region']==region}
  assert ids and ids<=done
  data=pq.read_table(path,columns=KEYS.split(','),filters=[('source_id','in',list(map(int,ids)))])
  m={str(r['source_id']):r for r in data.to_pylist()}
  assert set(m)==ids.intersection(tap) and len(m)==data.num_rows
  nmass=0
  for sid,r in m.items():
   other=tap[sid]
   for k in KEYS.split(',')[1:]:
    x=r[k];y=other[k]
    if (x is None or (isinstance(x,float) and not math.isfinite(x))) and not y:continue
    if k=='flags_flame':
     assert str(x)==y;continue
    assert np.float32(x)==np.float32(y),(sid,k,x,y)
    if k=='mass_flame':nmass+=1
  cmp.append(dict(region=region,n=len(ids),n_ap_xp=len(m),n_mass=nmass,equal_float32=True))
 (D/'crosscheck.json').write_text(json.dumps(cmp,indent=2)+'\n');print(cmp)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--download-only',action='store_true');a=p.parse_args();main(a.download_only)
