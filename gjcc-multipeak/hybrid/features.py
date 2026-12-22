"""Prediction-side code. Only inputs available to an observer are passed into models."""
from pathlib import Path
import os,sys,json,hashlib,functools,argparse,time,multiprocessing as mp
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
H=Path(__file__).resolve().parent; R=H.parent; E=H/'external'
sys.path.insert(0,str(R/'science'))
from select_field import read,obs
from inject import array,make,ML,digest
import numpy as np,pandas as pd,joblib
plan=json.loads((H/'design.json').read_text())
# Explicit whitelist: no flags of acceptance, truth, metadata from simulation, or keys.
NATIVE=['oo_period','sigma_period_days','eccentricity','a0_mas','a0_over_error','parallax_over_error',
        'reduced_chi2_orbit','scan_angle_delta_bic','n_clipped','gap']
PRIMARY=['f_G','f_n','f_span','f_sigma','f_ml4','f_mixed']
KEYS=['source_id','trial']
def filehash(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rel(a,b):
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.abs(np.log(a/b))
def add_native(x,o):
    """Attach numeric outputs of unrestricted public orbital fits. No cut columns."""
    x=x.copy()
    for k in NATIVE:x['o_'+k]=o[k].to_numpy(float)
    p=x.o_oo_period
    x['o_rel_sig']=x.o_sigma_period_days/p
    x['o_agree4']=rel(p,x.f_mp)
    x['o_raw']=rel(p,x.f_a_period); x['o_clean']=rel(p,x.f_b_period)
    x['o_ncycle']=x.f_span/p
    x['o_abs_year']=rel(p,365.25)
    x['o_snr']=x.o_a0_mas/x.f_sigma
    x['o_a_rchi']=x.f_a_rchi/x.o_reduced_chi2_orbit
    x['o_b_rchi']=x.f_b_rchi/x.o_reduced_chi2_orbit
    return x.replace([np.inf,-np.inf],np.nan)
def proposal(d,Y,ml4):
    """Generate physical candidate solutions. Rows of Y are AL sequences, not columns."""
    from orbits import refine
    a=array(d);n=len(Y)
    X=ML.feats(a,Y.T)
    pr=ml4.predict_proba(X);p4=np.where(pr[:,3]>pr[:,2],X[:,17],X[:,16])
    vals=dict(f_G=np.full(n,float(d['summary']['G'])),f_n=np.full(n,len(a)),
              f_span=np.full(n,np.ptp(a[:,0])*365.25),f_sigma=np.full(n,np.median(a[:,3])),
              f_ml4=pr[:,2]+pr[:,3],f_mixed=pr[:,3],f_mp=p4)
    vals.update({'f_x_'+key:X[:,i] for i,key in enumerate(ML.FEATURES)})
    # The ML4 ordering is kept, but neither peak is discarded on the basis of a score.
    fit=refine(a,Y,X[:,16:18].copy())
    for i,prefix in enumerate(['f_a_','f_b_']):
        for key,m in fit.items():vals[prefix+key]=m[:,i]
        pp=fit['period'][:,i]
        vals[prefix+'shift']=rel(pp,X[:,16+i])
        vals[prefix+'cycles']=vals['f_span']/pp
        vals[prefix+'annual']=rel(pp,365.25)
        vals[prefix+'agree_ml']=rel(pp,p4)
    vals['f_consensus']=rel(fit['period'][:,0],fit['period'][:,1])
    vals['f_rel_chi']=fit['rchi'][:,1]/np.maximum(fit['rchi'][:,0],1e-9)
    return vals
def work(sid):
    r=ROWS[sid];d=DATA[sid]
    Y,m=make(r,d)
    n=4*int(r['n_geom']);Y=Y[:n]
    assert np.all(m['kind'][:n]<2)
    a=proposal(d,Y,model)
    return dict(source_id=np.full(n,int(sid),dtype='int64'),trial=np.arange(n,dtype='int32'),
                check=np.asarray([digest(y) for y in Y],dtype='S64'),**a)
def compute(name,jobs):
    global ROWS,DATA,model
    ext=name=='external'
    src=E/'native.parquet' if ext else R/'science/field_pairs.parquet'
    rows=read(E/'layout.csv' if ext else R/'science/layout.csv')
    import orbits
    model=joblib.load(R/'mixed/mixed.joblib')
    DATA=obs(E/'field' if ext else R/'field')
    ROWS={r['source_id']:r for r in rows}
    assert {r['region'] for r in rows}==set(plan['external_regions'] if ext else plan['train_regions']+plan['cal_regions'])
    start=time.monotonic();output=[]
    order=sorted(ROWS,key=lambda s:-int(ROWS[s]['n_geom'])*len(DATA[s]['epochs']['t_ast_yr']))
    with mp.get_context('fork').Pool(jobs) as pool:
        for i,result in enumerate(pool.imap_unordered(work,order,chunksize=3),1):
            output.append(result)
            if i==1 or i%200==0 or i==len(order):print('stage1',name,i,len(order),round(time.monotonic()-start,1),flush=True)
    z=pd.DataFrame({k:np.concatenate([a[k] for a in output]) for k in output[0]})
    del output,DATA
    z=z.sort_values(KEYS,ignore_index=True)
    exp=pd.read_parquet(src,columns=KEYS+['hash','ml','ml_period']+NATIVE,filters=[('kind','<',2)]).sort_values(KEYS,ignore_index=True)
    assert len(z)==(100000 if ext else 200000)
    assert (z[KEYS]==exp[KEYS]).all().all() and not z.duplicated(KEYS).any()
    assert (z['check'].str.decode('ascii')==exp['hash']).all()
    assert np.allclose(z.f_ml4,exp.ml,atol=1e-12,rtol=0) and np.array_equal(z.f_mp,exp.ml_period)
    z=add_native(z.drop(columns='check'),exp)
    assert np.isfinite(z[['f_a_period','f_b_period']]).all().all()
    # Retain 64-bit periods and ML scores. Compact the other features for transport.
    for c in z:
        if c not in KEYS+['f_mp','f_ml4','o_oo_period','f_a_period','f_b_period']:z[c]=z[c].astype('float32')
    dst=H/(name+'_features.parquet')
    z.to_parquet(dst,index=False,compression='zstd')
    info=dict(sources=len(rows),series=len(z),n_fits=2*len(z),n_features=len(z.columns)-2,verified_hashes=len(z),stage_sha=filehash(dst),original_sha=filehash(src),ml4_sha=filehash(R/'mixed/mixed.joblib'))
    (H/(name+'_features.json')).write_text(json.dumps(info,indent=2))
    print(info)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('partition',choices=['development','external'])
    ap.add_argument('--jobs',type=int,default=6)
    args=ap.parse_args();compute(args.partition,args.jobs)
