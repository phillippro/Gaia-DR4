from hip.bhumi_one import extract
from getal import jobs
from pathlib import Path
import time
Path('esa').mkdir(exist_ok=True)
for i in jobs()[-1][1]:
 path=Path('esa/f'+str(i)+'.csv.gz')
 if path.exists():continue
 for k in range(3):
  try:
   extract(i,path);print(i,path.stat().st_size,flush=True);break
  except Exception as e:print(i,repr(e)[:150],flush=True);time.sleep(6)
