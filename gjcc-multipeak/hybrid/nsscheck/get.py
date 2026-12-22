"""Query ESA Gaia DR4 NSS for the five source-id intervals defining the observed sky fields."""
from pathlib import Path
import json,csv,hashlib,urllib.parse as parse,urllib.request as req,time,io,argparse,concurrent.futures as cf
D=Path(__file__).resolve().parent;RAW=D/'raw'
URL='https://gea.esac.esa.int/tap-server/tap/sync'
TABLES=['nss_'+t+s for s in ['','_supp'] for t in ['two_body_orbit','acceleration_astro','multiple_orbits']]
regions=json.loads((D.parent/'external'/'field'/'regions.json').read_text())
bounds=[(r['id_start'],r['id_end_exclusive']) for r in regions.values()]
def columns(t):
 c=['source_id','solution_type','significance','gof']
 if 'acceleration' not in t:c+=['period','period_error','eccentricity']
 if 'multiple' in t:c+=['period2','period2_error']
 return c
def query(t):
 clause=' OR '.join(f'(source_id>={a} AND source_id<{b})' for a,b in bounds)
 return f"SELECT TOP 100001 {','.join(columns(t))} FROM gaiadr4.{t} WHERE {clause}"
def valid(t,b):
 rd=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
 assert rd.fieldnames==columns(t),b[:130]
 rows=list(rd);assert len(rows)<50000
 for row in rows:
  sid=int(row['source_id'])
  assert any(a<=sid<b for a,b in bounds) and row['solution_type']
 return rows
def grab(t):
 q=query(t);h=RAW/(t+'.adql');f=RAW/(t+'.csv')
 if f.exists():
  assert h.read_text().strip()==q
  return valid(t,f.read_bytes())
 h.write_text(q+'\n')
 u=URL+'?'+parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=100001,QUERY=q))
 for j in range(5):
  try:
   b=req.urlopen(u,timeout=110).read()
   rows=valid(t,b)
   f.with_suffix('.tmp').write_bytes(b);f.with_suffix('.tmp').replace(f)
   print(t,len(rows),flush=True)
   return rows
  except Exception as exc:
   print(t,j,str(exc)[:140],flush=True)
   if j<4:time.sleep(2**(j+1))
 raise RuntimeError(t)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--jobs',type=int,default=2)
 a=p.parse_args();RAW.mkdir(exist_ok=True)
 with cf.ThreadPoolExecutor(a.jobs) as pool:list(pool.map(grab,TABLES))
