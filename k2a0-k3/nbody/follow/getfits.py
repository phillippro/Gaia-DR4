from download import *
from hashlib import sha256
import pandas as pd
jobs=[visit(m) for m in [58607,58612,58617,58631]]
for r in pd.concat([pd.read_csv('tpl.csv'),pd.read_csv('red.csv',comment='#').head(3)]).itertuples():
 jobs.append((r.file,'https://dr17.sdss.org/sas/dr17/apogee/spectro/redux/dr17/stars/apo25m/'+r.field+'/'+r.file))
sums={l.split()[1]:l.split()[0] for l in open('SHA256SUMS')}
def checked(job):
 name,url=job
 p=pathlib.Path(name)
 for i in range(3):
  if p.exists() and sha256(p.read_bytes()).hexdigest()==sums[name]:return
  get(job)
 if not p.exists() or sha256(p.read_bytes()).hexdigest()!=sums[name]:raise ValueError(name)
with ThreadPoolExecutor(4) as pool:list(pool.map(checked,jobs))
if not pathlib.Path('mam.txt').exists():get(('mam.txt','https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt'))
