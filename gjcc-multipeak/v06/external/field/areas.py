"""Independent sky draw excluding regions from every preceding test."""
import random,csv,hashlib,sys,json
from pathlib import Path
D=Path(__file__).resolve().parent
ROOT=D.parents[2]
SEED=271231
LEGACY=['field','hybrid/external/field','multi/external/field']
EXTRA=['epoch/split.csv','newtest/selection.csv','rv/sample.csv']
TABLE=['GaiaSource','Astrometry/EpochAstrometry','Astrophysical_parameters/ApXp']
def read(p):return list(csv.DictReader(Path(p).open()))
def manifest():
 prev=sorted({r['region'] for k in LEGACY for r in read(ROOT/k/'files.csv')})
 (D/'exclude.txt').write_text('\n'.join(prev)+'\n')
 ids=sorted({int(r['source_id']) for k in EXTRA for r in read(ROOT/k)})
 (D/'extra.csv').write_text('source_id\n'+''.join(str(x)+'\n' for x in ids))
def occupied(k,ids):
 n=int(k[0],16)
 for a in k[1:]:n=4*n+int(a)
 return any((v>>(35+2*(13-len(k))))==n for v in ids)
def draw():
 ids=list(map(int,(D/'extra.csv').read_text().split()[1:]))
 prev=(D/'exclude.txt').read_text().split()
 assert len(prev)==23
 rng=random.Random(SEED)
 avail=[r['region'] for r in read(D/'all_regions.csv') if int(r['gaia_source_files'])==1 and all(k[:2]!=r['region'][:2] for k in prev)]
 avail=[k for k in avail if not occupied(k,ids)]
 result=[]
 for b in '0123456789AB':
  a=sorted(k for k in avail if k.startswith(b))
  if a:result.append(rng.choice(a))
 while len(result)<12:
  a=sorted(k for k in avail if all(k[:2]!=r[:2] for r in result));result.append(rng.choice(a))
 assert len(result)==len(set(v[:2] for v in result))==12
 return result
def makefiles(path,ap):
 drawlist=draw()
 vals={};checks={}
 for t in TABLE:
  f=Path(ap) if t==TABLE[2] else Path(path)/t/'_MD5SUM.txt'
  checks[t]=hashlib.sha256(f.read_bytes()).hexdigest()
  vals[t]={l.split()[1].lstrip('./'):l.split()[0] for l in f.read_text().splitlines()}
 with (D/'files.csv').open('w',newline='') as h:
  w=csv.writer(h); w.writerow(['region','order','table','relative_path','expected_md5'])
  for i,k in enumerate(drawlist):
   for t in TABLE:
    rel=f"data/region={k}/sector_001/{t.split('/')[-1]}_{k}_001_001.parquet"
    w.writerow([k,i,t,t+'/'+rel,vals[t][rel]])
 (D/'md5_sources.json').write_text(json.dumps(checks,indent=2)+'\n')
if __name__=='__main__':
 if len(sys.argv)>1:manifest();makefiles(*sys.argv[1:])
 print(draw())
def drawcheck():
 reg=draw()
 rows=read(D/'files.csv')
 assert len(rows)==36
 for i,r in enumerate(rows):
  k=reg[i//3];t=TABLE[i%3]
  assert r['region']==k and int(r['order'])==i//3 and r['table']==t
  assert r['relative_path']==f"{t}/data/region={k}/sector_001/{t.split('/')[-1]}_{k}_001_001.parquet"
 return rows
