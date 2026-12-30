"""Checkpoint and package small scientific products from one cluster."""
from pathlib import Path
import json,gzip,hashlib,sys,os,platform,subprocess,io
import pandas as pd,numpy as np
side=int(os.environ['SIDE'])
d=pd.read_csv('input/sample.csv')
d=d[d.side==side].copy()
assert len(d)==d.source_id.nunique()==551
assert d.source_id.dtype==np.int64
ids=set(map(str,d.source_id))
c=pd.concat([pd.read_csv('output/'+k+'.counts.csv') for k in ['pilot','survey']])
assert c.source_id.nunique()==len(c)==551 and set(c.source_id)==set(d.source_id) and (c.used==c.n).all()
work=Path('work')
def read(key,sid):
 p=work/key/(sid+'.json')
 if not p.is_file():return None
 x=json.loads(p.read_text())
 assert x['source_id']==sid
 return x
allrows={s:{k:read(k,s) for k in ('al','joint','dynamics','deep','stress')} for s in sorted(ids)}
early='--partial' in sys.argv
stats={}
for key in ('al','joint','dynamics','deep','stress'):
 have={s for s,y in allrows.items() if y[key] is not None}
 need=ids
 if key in ('deep','stress'):
    need={s for s,y in allrows.items() if y['al']['bic']>15}
    if key=='stress':need|=set(map(str,d.loc[d.deltaBIC>20,'source_id']))
 print(key,len(have),'expected',len(need))
 if not early:assert have==need
 stats[key]=len(have)
for row in d.itertuples():
 q=allrows[str(row.source_id)]
 assert q['al']['n']==row.n and len(q['al']['elements'])==3
 if q['joint']:assert q['joint']['nrv']<=q['joint']['nraw']
 if q['deep']:assert q['deep']['deep_exceed']>=6 or q['deep']['complete_null']
if not early:
 rv=pd.read_csv('raw/vel.csv')
 assert len(rv)==sum(v['joint']['nraw'] for v in allrows.values())
 assert set(rv.source_id)<=set(d.source_id)
hashes={}
for p in sorted(list(Path('src').glob('*.py'))+list(Path('input').glob('*.csv'))+list(Path('raw').glob('*.vot'))+[Path('raw/vel.csv'),Path('src/run.sh')]):
 if not p.is_file():continue
 h=hashlib.sha256()
 with p.open('rb') as f:
    for buf in iter(lambda:f.read(2**20),b''):h.update(buf)
 hashes[str(p)]=h.hexdigest()
receipts={p.name:p.read_text().strip() for p in Path('raw').iterdir() if p.suffix in ('.tap','.delivery','.extent')}
env=subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True).splitlines()
bundle=dict(side=side,stars=allrows,sha256=hashes,counts=stats,receipts=receipts,python=sys.version,environment=env)
name='output/'+('partial' if early else 'results')+str(side)+'.json.gz'
with gzip.open(name+'.tmp','wt') as f:json.dump(bundle,f,allow_nan=False)
Path(name+'.tmp').replace(name)
print(name,Path(name).stat().st_size)
