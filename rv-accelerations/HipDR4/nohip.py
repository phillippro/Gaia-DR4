"""Refit only the candidate sample without the early astrometry to test period leverage."""
import joint as j
from assess import quality
from pathlib import Path
import sys,time,os
import numpy as np,pandas as pd
def refit(arg):
 i,d,p=arg
 j.hip[i]=j.hip[i][:0]
 return j.solve(i,d,dense=True,initial=p,limits=True)
def run(watch=False,n=3):
 j.load();dest=Path('nohip');dest.mkdir(exist_ok=True)
 with j.mp.get_context('fork').Pool(n) as pool:
  for _ in range(500 if watch else 1):
   for f in sorted(Path('deep').glob('*.ok')):
    path=dest/(f.stem+'.parquet')
    if path.exists():continue
    al=j.read_al(['al/'+path.name])
    tasks=[]
    file=Path('deep')/(f.stem+'_ref.parquet')
    if file.exists():
     q=quality(pd.read_parquet(file))
     tasks=[(b.source_id,al[b.source_id],j.topars(b)) for b in q[q.joint].itertuples()]
    rows=list(pool.imap_unordered(refit,tasks))
    p=quality(pd.DataFrame(rows)) if rows else pd.DataFrame()
    p.to_parquet(path.with_suffix('.tmp'),index=False);os.replace(path.with_suffix('.tmp'),path)
    print(path,len(rows),time.ctime(),flush=True)
   if watch:time.sleep(5)
if __name__=='__main__':run('watch' in sys.argv)
