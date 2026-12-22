"""Exact public OpenOrbit selection and frozen ML4 on identical physical field injections."""
import argparse,time,sys,os,json,hashlib,traceback,shutil,multiprocessing as mp
from select_field import read,D,R,obs
from inject import make,score,digest,module,SEED,ML
import numpy as np,joblib
import pyarrow as pa,pyarrow.parquet as pq
OO=module('official',R/'openorbit/run.py')
COLUMNS='status reason error triage_pass first_pass rule_A in_catalog period_days sigma_period_days eccentricity a0_mas a0_over_error parallax_over_error reduced_chi2_orbit scan_angle_delta_bic n_clipped gap k'.split()
def init(layout,field,out,smoke):
    global DATA,ROWS,model,OUT,SMOKE
    OUT=out;SMOKE=smoke
    ROWS={r['source_id']:r for r in read(layout)}
    DATA={k:v for k,v in obs(field).items() if k in ROWS}
    assert len(DATA)==len(ROWS)
    model=joblib.load(R/'mixed/mixed.joblib')
    OUT.mkdir(exist_ok=True,parents=True)
def filehash(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fit(sid):
    d=DATA[sid];r=ROWS[sid]
    if SMOKE:r=dict(r,n_geom=25,cells=' '.join(map(str,range(25))))
    out=OUT/(sid+'.parquet');tmp=out.with_suffix('.tmp')
    start=time.process_time()
    Y,metadata=make(r,d)
    hashes=[digest(y) for y in Y]
    if out.exists():
        saved=pq.read_table(out,columns=['hash','source_id']).to_pydict()
        assert saved['hash']==hashes and set(saved['source_id'])=={int(sid)},'incompatible cache'
        return sid,len(Y),0
    sc=score(model,d,Y);F=[]
    for i,y in enumerate(Y):
        row=OO.solve(d,y)
        assert digest(y)==hashes[i] and row['in_catalog'] in (0,1)
        # A native, explicit failed non-detection counts in the denominator.
        # Reproduce it on unmodified input. Any inconsistent retry is fatal.
        if row.get('error') or row['status']=='failed':
            assert row['status']=='failed' and row['in_catalog']==0 and row['error']
            retry=OO.solve(d,y.copy())
            assert all(row[c]==retry[c] for c in ['error','status','in_catalog'])
            print('reproduced rejection',sid,i,row['error'],flush=True)
        F.append(row)
    fields={k:np.repeat(v,len(Y)) if np.isscalar(v) else v for k,v in metadata.items()}
    fields.update(hash=hashes,ml=sc[:,0],ml_period=sc[:,1])
    for k in COLUMNS:
        v=[f.get(k) for f in F]
        if k in ('error','status','reason'):fields[k]=[str(u or '') for u in v]
        elif k in ('triage_pass','first_pass','rule_A','in_catalog'):fields[k]=np.asarray([int(u or 0) for u in v],dtype='int8')
        else:fields[k]=np.asarray(v,float)
    fields['oo']=fields.pop('in_catalog')
    fields['oo_period']=fields.pop('period_days')
    pq.write_table(pa.table(fields),tmp,compression='zstd')
    tmp.replace(out)
    return sid,len(Y),round(time.process_time()-start,3)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=8)
    ap.add_argument('--layout',type=type(D),default=D/'layout.csv')
    ap.add_argument('--field',type=type(D),default=R/'field')
    ap.add_argument('--smoke',action='store_true')
    args=ap.parse_args()
    out=D/('demo' if args.smoke else 'parts')
    init(args.layout,args.field,out,args.smoke)
    order=sorted(ROWS,key=lambda s:-int(ROWS[s]['n_geom'])*len(DATA[s]['epochs']['t_ast_yr']))
    if args.smoke:order=[next(s for s,r in ROWS.items() if int(r['g_bin'])==b) for b in range(4)]
    start=time.monotonic();cpu=0.;n=0
    print('OpenOrbit public release',OO.gaiamock.__version__,'sources',len(order),'jobs',args.jobs,flush=True)
    with mp.get_context('fork').Pool(args.jobs) as p:
        for j,(sid,k,seconds) in enumerate(p.imap_unordered(fit,order),1):
            n+=k;cpu+=seconds
            if j%10==0 or j==len(order) or j<=4:print(j,len(order),n,round(cpu,2),round(time.monotonic()-start,2),flush=True)
    files=[str(out/(s+'.parquet')) for s in order]
    dst=D/('demo.parquet' if args.smoke else 'field_pairs.parquet')
    # Limit peak Arrow memory while aggregating thousands of small source files.
    tmp=dst.with_suffix('.parquet.tmp')
    with pq.ParquetWriter(tmp,pq.read_schema(files[0]),compression='zstd') as writer:
        for i in range(0,len(files),300):
            table=pa.concat_tables([pq.read_table(f,use_threads=False) for f in files[i:i+300]])
            writer.write_table(table.combine_chunks())
    assert pq.read_metadata(tmp).num_rows==n
    tmp.replace(dst)
    if not args.smoke:
        report=dict(stars=len(order),rows=n,layout_sha=filehash(args.layout),ml4_sha=filehash(R/'mixed/mixed.joblib'),
            solver_version=OO.gaiamock.__version__,seed=SEED,output_sha=filehash(dst))
        (D/'field_run.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
