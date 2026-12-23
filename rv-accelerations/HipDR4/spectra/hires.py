import requests
from pathlib import Path
p=Path(__file__).parent
u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
for table,name in [('J/AJ/153/208/table1','hires')]:
 try:
  r=requests.get(u,params={'-source':table,'-out.all':1,'-out.max':'unlimited'}, timeout=100);r.raise_for_status();print(len(r.content),r.text[200:600])
  (p/(name+'.tsv')).write_bytes(r.content)
 except Exception as e:print(e)
