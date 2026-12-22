"""Download in bounded batches. The consumer reduces and deletes its verified copies."""
from grab import *
from areas import draw,read
import os
def main():
 root=Path(os.environ.get('GAIA6_RAW',D/'raw'));root.mkdir(exist_ok=True)
 rows=read(D/'files.csv')
 for i,k in enumerate(draw()[::-1] if "--reverse" in sys.argv else draw()):
  group=[r for r in rows if r['region']==k];assert len(group)==3
  if (D/'parts'/f'{k}.done').exists():continue
  while any(f.name.endswith('.parquet') and f.name.split('_')[1]!=k for f in root.iterdir()):time.sleep(.6)
  print('starting',k,time.ctime(),flush=True)
  with cf.ThreadPoolExecutor(3) as pool:list(pool.map(grab,group))
  print('downloaded',k,time.ctime(),flush=True)
if __name__=='__main__':main()
