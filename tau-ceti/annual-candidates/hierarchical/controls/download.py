import urllib.request as u,io,pandas as pd,sys,concurrent.futures as cf,time
from pathlib import Path
from reduce import reduce
def get(s):
 f=Path('raw/%s.parquet'%s)
 if f.exists():return
 try:
  url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+%d&FORMAT=csv'%s
  a=u.urlopen(url,timeout=110).read()
  assert a.endswith(b'\n')
  d=pd.read_csv(io.BytesIO(a));assert d.source_id.eq(s).all() and len(d)
  r=pd.DataFrame(reduce(d),columns=cols)
  r.to_parquet(f,index=False);print(s,len(r),flush=True)
 except Exception as e:print(s,'err',repr(e),flush=True)
cols=pd.read_csv('visits.csv.gz',nrows=0).columns
Path("raw").mkdir(exist_ok=True)
with cf.ThreadPoolExecutor(int(sys.argv[1])) as pool:list(pool.map(get,pd.read_csv('freeze.csv').source_id.iloc[:int(sys.argv[2])]))
