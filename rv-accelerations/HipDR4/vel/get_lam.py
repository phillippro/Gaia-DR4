"""Check individual LAMOST visits against public DR12 v2.0 SQL catalogue."""
import csv,re,requests,time,io,sys
from pathlib import Path
import duckdb
B=duckdb.connect(config={'threads':1,'memory_limit':'120MB'})
site='https://lamost.org/dr12/v2.0/sql'
s=requests.Session()
r=s.get(site,timeout=35);r.raise_for_status()
t=re.search(r'csrf_token = "([^"]+)"',r.text)
hdr={'Referer':site}
if t:hdr['X-CSRFToken']=t[1]
cache=Path('bands');cache.mkdir(exist_ok=True)
for inst in ('MRS','LRS'):
 ids=B.execute(f"""select distinct obsid from 'raw_lamost.parquet' semi join '../parent.csv' using(source_id) where inst='{inst}' and obsid is not null order by 1""").fetchall()
 if inst=='MRS':fields='obsid,band,coadd,lmjm,snr,rv_b1,rv_b1_err,rv_b_flag,rv_r1,rv_r1_err,rv_r_flag,rv_br1,rv_br1_err,rv_br_flag,rv_lasp1,rv_lasp1_err,bad_b,bad_r,fibermask,moon_flg';table='med_catalogue'
 else:fields='obsid,mjd,snrg,snrr,snri,class,subclass,z,z_err,offsets,offsets_v,fibermask';table='catalogue'
 out=[]
 for i in range(0,len(ids),90):
  part=ids[i:i+90];keys=','.join(str(k) for k, in part)
  q=f"select {fields} from {table} where obsid in ({keys}) order by obsid limit 10000"
  import hashlib
  dst=cache/(hashlib.sha256(q.encode()).hexdigest()+'.csv')
  if not dst.is_file():
   for attempt in range(4):
    try:
     x=s.post(site+'/q',data={'sql':q,'output.fmt':'csv'},headers=hdr,timeout=45)
     x.raise_for_status()
     assert x.content.decode('utf-8-sig').startswith(fields),(x.status_code,x.text[:100])
     data=list(csv.DictReader(io.StringIO(x.content.decode('utf-8-sig'))))
     assert len(data)<10000 and {int(z['obsid']) for z in data}=={k for k, in part}
     dst.write_bytes(x.content);break
    except Exception:
     if attempt==3:raise
     time.sleep(2**attempt)
  arr=list(csv.DictReader(io.StringIO(dst.read_bytes().decode('utf-8-sig'))))
  assert {int(z['obsid']) for z in arr}=={k for k, in part}
  out.extend(arr);print(inst,len(ids),i,len(arr),flush=True)
 with open('lamost_'+inst+'_qc.csv','w',newline='') as fh:
  wr=csv.DictWriter(fh,fieldnames=fields.split(','));wr.writeheader();wr.writerows(out)
