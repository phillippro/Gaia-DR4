"""Cross-check public mirror rows against independent Gaia DataLink source files."""
from pathlib import Path
import time,csv,os,io,hashlib,urllib.request,urllib.parse,json,zipfile
import xml.etree.ElementTree as ET
D=Path(__file__).resolve().parent
cache=D/'checks';cache.mkdir(exist_ok=True)
def getxml(s):
 target=cache/(s+'.xml')
 if not target.exists():
  q=dict(ID=s,RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='votable')
  url="https://gea.esac.esa.int/data-server/data?"+urllib.parse.urlencode(q)
  b=urllib.request.urlopen(url,timeout=150).read()
  if b.startswith(b'PK'):
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    n,=[v for v in z.namelist() if v.endswith(('.xml','.vot','.votable'))]
    b=z.read(n)
  ids=[r.get('value') for r in ET.fromstring(b).iter() if r.tag.endswith('PARAM') and r.get('name')=='source_id']
  assert ids==[s]
  target.write_bytes(b)
 return target
def main():
 import numpy as np
 from gaiamock.dr4.epochs import reduce_epoch_astrometry,SCIENCE_KEYS
 from astropy.table import Table
 from audit import load_catalogue
 a=load_catalogue()
 ids=[]
 for region in ['801032','03221','1332']:
  for grp in [0,3]:
   sid=next(k for k,r in a.items() if r['summary']['region']==region and r['summary']['bin']==grp)
   ids.append(sid)
 report=[]
 for s in ids:
  try:t=getxml(s)
  except Exception as e:print(str(e)[:120]);continue
  b=reduce_epoch_astrometry(Table.read(t,format='votable',use_names_over_ids=True),gate4=a[s]['summary']['G']<6)
  ep=a[s]['epochs']
  assert list(b['transit_id'])==ep['transit_id']
  r=dict(source_id=s,n=len(b['transit_id']),sha256=hashlib.sha256(t.read_bytes()).hexdigest())
  for key in SCIENCE_KEYS:
   r['max_abs_'+key]=float(np.max(np.abs(b[key]-ep[key]),initial=0.))
  report.append(r)
  print(r,flush=True)
  with (D/'mirror_crosscheck.csv').open('w',newline='') as h:
   w=csv.DictWriter(h,fieldnames=list(report[0]));w.writeheader();w.writerows(report)
if __name__=='__main__':main()
