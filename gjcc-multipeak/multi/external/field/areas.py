"""Reconstruct the draw, optionally remaking files.csv from Gaia DR4 checksums."""
from pathlib import Path
import random,sys,csv,hashlib
D=Path(__file__).resolve().parent
def draw():
 f=list(csv.DictReader((D/'all_regions.csv').open()))
 prev=set((D/'exclude.txt').read_text().split())
 assert len(prev)==18
 r=random.Random(271227)
 reg=[r.choice(sorted(j['region'] for j in f if j['region'].startswith(b) and int(j['gaia_source_files'])==1 and all(j['region'][:2]!=v[:2] for v in prev))) for b in '1358A']
 extra=[int(t['source_id']) for t in csv.DictReader((D/'extra.csv').open())]
 def occupied(k):
  n=int(k[0],16)
  for value in k[1:]:n=4*n+int(value)
  return any(sid>>(35+2*(13-len(k)))==n for sid in extra)
 for idx,b in enumerate('1358A'):
  while occupied(reg[idx]):
   reg[idx]=r.choice(sorted(j['region'] for j in f if j['region'].startswith(b) and int(j['gaia_source_files'])==1 and all(j['region'][:2]!=v[:2] for v in prev)))
 assert not set(reg)&prev
 return reg
def main(manifest=None):
 reg=draw(); print(reg)
 if manifest:
  files=[];md={}
  for table in ['GaiaSource','Astrometry/EpochAstrometry']:
   path=Path(manifest)/table/'_MD5SUM.txt'; md[table]=dict((x.split()[1].lstrip('./'),x.split()[0]) for x in path.read_text().splitlines())
   print(table,hashlib.sha256(path.read_bytes()).hexdigest())
  for i,k in enumerate(reg):
   for t in md:
    src=f"data/region={k}/sector_001/{t.split('/')[-1]}_{k}_001_001.parquet"
    files.append(dict(region=k,order=i,table=t,relative_path=t+'/'+src,expected_md5=md[t][src]))
  with (D/'files.csv').open('w',newline='') as fh:
   w=csv.DictWriter(fh,fieldnames=list(files[0])); w.writeheader();w.writerows(files)
 rows=list(csv.DictReader((D/'files.csv').open()))
 assert len(rows)==10
 assert reg==[z['region'] for z in rows if z['table']=='GaiaSource']==[z['region'] for z in rows if z['table']=='Astrometry/EpochAstrometry']
if __name__=='__main__':main(*sys.argv[1:])
def drawcheck():
 main()
 rows=list(csv.DictReader((D/'files.csv').open()))
 regions=draw()
 assert len({r['relative_path'] for r in rows})==10
 for r in rows:
  t=r['table'];k=r['region']
  assert regions[int(r['order'])]==k
  assert r['relative_path']==f"{t}/data/region={k}/sector_001/{t.split('/')[-1]}_{k}_001_001.parquet"
 return rows
