from delivery import *
import csv,io,gzip
sid=[r['source_id'] for r in csv.DictReader(open('input/K2A0_1102.csv'))][int(os.environ['SIDE'])::2]
cols='source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2'.split(',')
url=AIP+'tap/async/'+Path('raw/vel.tap').read_text().strip()
meta=read(url)
Path('raw/vel.xml').write_bytes(meta)
n=int(next(t.text for t in ET.fromstring(meta).iter() if t.attrib.get('id')=='nrows'))
def get(fmt):
 req=request.Request(url+'/results/'+fmt,headers={'Accept-Encoding':'gzip','User-Agent':USER_AGENT})
 with request.urlopen(req,timeout=180) as f:
    print(fmt,time.ctime(),f.status,f.headers.get('Content-Type'),f.headers.get('Content-Encoding'))
    blob=f.read()
 if blob.startswith(b'\x1f\x8b'):blob=gzip.decompress(blob)
 print('File',fmt,len(blob),blob[:120])
 Path('raw/rv_'+fmt+'.body').write_bytes(blob)
 if fmt=='csv':rows=list(csv.DictReader(io.StringIO(blob.decode())))
 elif fmt=='votable':
    root=ET.fromstring(blob)
    names=[k.get('name') for k in root.findall('.//{*}FIELD')]
    rows=[dict(zip(names,[x.text or '' for x in row])) for row in root.findall('.//{*}TR')]
 else:
    import pandas as pd
    z=pd.read_parquet(io.BytesIO(blob));z.source_id=z.source_id.astype(str)
    rows=z.to_dict(orient='records')
 assert n==len(rows) and set(cols)<=set(rows[0]) and set(str(r['source_id']) for r in rows)<=set(sid)
 assert len(set((r['source_id'],r['transit_id']) for r in rows))==n
 with open('raw/verified.tmp','w') as fp:
    w=csv.DictWriter(fp,cols,extrasaction='ignore');w.writeheader();w.writerows(rows)
 Path('raw/verified.tmp').replace('raw/verified.csv')
 print('Verified',n,time.ctime())
if not Path("raw/vel.xml").exists():raise ValueError('Missing XML')
for fmt in ['parquet','csv','votable']:
 try:get(fmt);break
 except Exception as e:
    print(time.ctime(),fmt,repr(e))
    if hasattr(e,'read'):print(e.read(220))
    if getattr(e,'code',0) in [403,401,429]:raise
else:raise IOError('Archive export failed')
