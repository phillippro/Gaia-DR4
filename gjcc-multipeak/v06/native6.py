"""Construct paired 0.6 sky benchmark and rerun the official solver on each row. No test-dependent options."""
from pathlib import Path
import os,sys,time,json,argparse,multiprocessing as mp,random,hashlib
for n in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[n]='1'
D=Path(__file__).resolve().parent;R=D.parent;E=D/'external'
sys.path.insert(0,str(R/'science'))
from select_field import read,write
from inject import make
import run_field as job
import pyarrow as pa,pyarrow.parquet as pq
import numpy as np
plan=json.loads((D/'protocol.json').read_text())
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def layout():
    t=read(E/'host/hosts.csv')
    prior=set()
    prev=set()
    for name in ['epoch/split.csv','newtest/selection.csv','field/selection.csv','hybrid/external/field/selection.csv','multi/external/field/selection.csv']:
        a=read(R/name)
        prev.update(z['source_id'] for z in a)
        if 'field/' in name:prior.update(z['region'] for z in a)
    assert len(prior)==23
    regions={s['region'] for s in t}
    assert set(plan['fields'])==regions and not {i[:2] for i in regions}&{i[:2] for i in prior}
    assert not set(s['source_id'] for s in t)&prev
    t=[s for s in t if s['usable']=='True' and s['valid']=='True' and s['method']=='FLAME']
    rows=[]
    for b in range(4):
        sub=sorted([s for s in t if int(s['g_bin'])==b],key=lambda r:int(r['random_index']))
        cells=list(range(25))*plan['per_cell']
        random.Random(plan['layout_seed']+b).shuffle(cells)
        assert 0<len(sub)<=len(cells)
        for i,s in enumerate(sub):
            u=cells[i::len(sub)]
            rows.append(dict(s,n_geom=len(u),cells=' '.join(map(str,u))))
        print('G bin',b,'stars',len(sub),'orbits',len(cells),flush=True)
    assert len(set(s['source_id'] for s in rows))==len(rows)
    assert sum(s['n_geom'] for s in rows)==500000
    assert {s['region'] for s in rows}==regions
    tmp=E/'layout.tmp'
    write(tmp,rows)
    if (E/'layout.csv').exists():assert sha(tmp)==sha(E/'layout.csv')
    tmp.replace(E/'layout.csv')
    return rows
def primary(r,d):
    y,meta=make(r,d);n=4*int(r['n_geom'])
    assert (meta['kind'][:n]<2).all()
    return y[:n],{k:v if np.isscalar(v) else v[:n] for k,v in meta.items()}
def run(jobs):
    rows=layout();folder=D/'_native'
    job.make=primary;job.init(E/'layout.csv',E/'field',folder,False)
    assert job.OO.gaiamock.__version__=='1.1.0'
    # The checkpoint is bound to the frozen inputs and solver adapter.
    tags={str(p.relative_to(R)):sha(p) for p in [D/'protocol.json',E/'layout.csv',E/'field/SB.json.gz',R/'science/run_field.py',R/'science/inject.py',R/'openorbit/run.py',R/'mixed/mixed.joblib',D/'native6.py']}
    prev=folder/'provenance.json'
    if prev.exists():assert json.loads(prev.read_text())==tags
    else:prev.write_text(json.dumps(tags,indent=2))
    ids=sorted(job.ROWS,key=lambda s:-len(job.DATA[s]['epochs']['t_ast_yr'])*int(job.ROWS[s]['n_geom']))
    start=time.monotonic();dur=0;n=0
    with mp.get_context('fork').Pool(jobs) as p:
        for j,(sid,k,cpu) in enumerate(p.imap_unordered(job.fit,ids,chunksize=1),1):
            n+=k;dur+=cpu
            if j<4 or j%20==0 or j==len(ids):print('native',j,len(ids),n,round(dur,2),round(time.monotonic()-start,2),flush=True)
    assert n==2000000
    dst=E/'native.parquet';tmp=dst.with_suffix('.tmp')
    files=[folder/(s+'.parquet') for s in sorted(ids,key=int)]
    with pq.ParquetWriter(tmp,pq.read_schema(files[0]),compression='zstd') as w:
        for j in range(0,len(files),120):
            w.write_table(pa.concat_tables([pq.read_table(f,use_threads=False) for f in files[j:j+120]]).combine_chunks())
    assert pq.read_metadata(tmp).num_rows==n
    tmp.replace(dst)
    (E/'native_check.json').write_text(json.dumps(dict(input_sha256=tags,rows=n,stars=len(ids),
        native_sha256=sha(dst),version=job.OO.gaiamock.__version__),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--jobs',type=int,default=9);p.add_argument('--layout-only',action='store_true')
    a=p.parse_args()
    if a.layout_only:layout()
    else:run(a.jobs)
