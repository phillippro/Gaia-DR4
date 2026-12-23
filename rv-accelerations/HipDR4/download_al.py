"""Fetch AIP raw tables with resumable anonymous UWS jobs. Use reduced al/ for offline fits."""
from big import js
from aipmore import go
from getal import jobs
from pathlib import Path
import sys
def blocks():
 j=jobs()
 return (j[:5]+list(js(5,11,6))+list(js(11,27,8))+list(js(27,93,6))+j[93:103])
if __name__=='__main__':
 Path('astro').mkdir(exist_ok=True)
 ids=[i for _,v in blocks() for i in v]
 assert len(ids)==len(set(ids))==10300
 for key,v in blocks():
  if len(sys.argv)>1 and key not in sys.argv[1:]:continue
  go((key,v))
  if not Path('astro/'+key+'.vot').exists():raise SystemExit(f'Incomplete {key}. Check the status of the UWS job before retrying.')
