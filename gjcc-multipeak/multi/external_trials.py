"""Build an untouched, region-held, physically paired blinded benchmark.
Run: python -B multi/external_trials.py --jobs 8
"""
import sys,os,json,random,hashlib,argparse,csv,multiprocessing as mp,time
from pathlib import Path
H=Path(__file__).resolve().parent
R=H.parent
E=H/'external'
sys.path.insert(0,str(R/'science'))
from select_field import read,write
import run_field as live
from inject import make,SEED
import pyarrow as pa,pyarrow.parquet as pq
import numpy as np
plan=json.loads((H/'design.json').read_text())
def layout():
    old=read(R/'hybrid/external/field/selection.csv')+read(R/'epoch/split.csv')+read(R/'newtest/selection.csv')+read(R/'field/selection.csv')
    blocked={r['source_id'] for r in old}
    all_rows=read(E/'host/hosts.csv')
    assert set(z['region'] for z in all_rows)==set(plan['external_regions'])
    eligible=[x for x in all_rows if x['usable']=='True' and x['valid']=='True' and x['method']=='FLAME' and x['source_id'] not in blocked]
    output=[]
    for b in range(4):
        sub=sorted([r for r in eligible if int(r['g_bin'])==b],key=lambda r:int(r['random_index']))
        assert len(sub)>0
        cells=[c for c in range(25) for k in range(plan['external_cell_geometries'])]
        random.Random(plan['test_shuffle']+b).shuffle(cells)
        for j,r in enumerate(sub):
            draws=cells[j::len(sub)]
            if draws:
                output.append(dict(**r,n_geom=len(draws),cells=' '.join(map(str,draws))))
        print('G group',b,'eligible',len(sub),'geometries',len(cells),flush=True)
    assert len(set(r['source_id'] for r in output))==len(output)
    assert set(r['region'] for r in output)==set(plan['external_regions'])
    write(E/'layout.csv',output)
    return output
def primary(r,d):
    Y,t=make(r,d)
    n=4*int(r['n_geom'])
    assert (t['kind'][:n]<2).all()
    return Y[:n],{k:v if np.isscalar(v) else v[:n] for k,v in t.items()}
def start(jobs):
    rows=layout()
    cache=H/'_native'
    live.make=primary
    live.init(E/'layout.csv',E/'field',cache,False)
    ids=sorted(live.ROWS,key=lambda s:-int(live.ROWS[s]['n_geom'])*len(live.DATA[s]['epochs']['t_ast_yr']))
    start=time.monotonic();cpu=0;n=0
    with mp.get_context('fork').Pool(jobs) as pool:
        for j,(sid,k,sec) in enumerate(pool.imap_unordered(live.fit,ids),1):
            cpu+=sec;n+=k
            if j<=2 or j%20==0 or j==len(ids):print('progress',j,len(ids),n,round(cpu,2),round(time.monotonic()-start,2),flush=True)
    assert n==200000
    files=[cache/(s+'.parquet') for s in ids]
    dst=E/'native.parquet'
    with pq.ParquetWriter(dst.with_suffix('.tmp'),pq.read_schema(files[0]),compression='zstd') as writer:
        for i in range(0,len(files),200):
            z=pa.concat_tables([pq.read_table(p,use_threads=False) for p in files[i:i+200]])
            writer.write_table(z.combine_chunks())
    assert pq.read_metadata(dst.with_suffix('.tmp')).num_rows==n
    dst.with_suffix('.tmp').replace(dst)
    (E/'native_check.json').write_text(json.dumps(dict(sources=len(ids),n=n,solver=live.OO.gaiamock.__version__,seed=SEED,
        layout_sha=live.filehash(E/'layout.csv'),sha=live.filehash(dst)),indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--jobs',type=int,default=8);a.add_argument('--layout-only',action='store_true')
    args=a.parse_args()
    if args.layout_only:layout()
    else:start(args.jobs)
