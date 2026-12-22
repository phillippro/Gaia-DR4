"""Reconstruct the random region draw. Optional validation against two Flatiron manifests."""
import csv,random,hashlib,sys
from pathlib import Path
D=Path(__file__).resolve().parent
def chosen():
 rows=list(csv.DictReader((D/'all_regions.csv').open()))
 rng=random.Random(261222)
 a=['801032']
 for c in '0123456789AB':
  pool=sorted(r['region'] for r in rows if r['region'].startswith(c) and int(r['gaia_source_files'])==1 and r['region']!='801032')
  a.append(rng.choice(pool))
 return a
def drawcheck():
 a=chosen()
 dat=list(csv.DictReader((D/'files.csv').open()))
 assert len(a)==13 and len(dat)==26 and len({r['relative_path'] for r in dat})==26
 for table in ['GaiaSource','Astrometry/EpochAstrometry']:
  assert [r['region'] for r in dat if r['table']==table]==a
 for r in dat:
  assert r['relative_path']==f"{r['table']}/data/region={r['region']}/sector_001/{r['table'].split('/')[-1]}_{r['region']}_001_001.parquet"
  assert a[int(r['order'])]==r['region']
 return dat
def rawcheck(dir):
 dat=drawcheck()
 meta={}
 for table in ['GaiaSource','Astrometry/EpochAstrometry']:
  m=Path(dir)/table/'_MD5SUM.txt'
  meta[table]=hashlib.sha256(m.read_bytes()).hexdigest()
  src={table+'/'+line.split()[1].lstrip('./'):line.split()[0] for line in m.read_text().splitlines()}
  for f in dat:
   if f['table']==table:assert f['expected_md5']==src[f['relative_path']]
 return meta
if __name__=='__main__':
 print('Validated',len(drawcheck()),'file identities in regions',chosen())
 if len(sys.argv)>1:print(rawcheck(sys.argv[1]))
