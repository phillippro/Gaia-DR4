"""Multi-frequency search using AL vectors and frozen 0.4 scores only. No orbital truth is used."""
from pathlib import Path
import os,sys,hashlib,json,time,multiprocessing as mp,argparse
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
M=Path(__file__).resolve().parent
R=M.parent; V=R/'hybrid'; E=M/'external'
sys.path.insert(0,str(V))
from features import array,make,obs,read,digest,ML,KEYS,filehash,NATIVE,add_native,proposal,joblib,np,pd
from blind import checklock
from model import score
from refine import refine,build
labels=['refit_raw','refit_clean','independent_2','independent_3','half','double','annual_plus','annual_minus','long_1','long_2','long_3','long_4']
fields=['period','ecc','rchi','gain','cvgain','sigp','robust','boundary','phasegap','vmax','cond','outlier','gap','snr','seed','clean']
plan=json.loads((M/'design.json').read_text())
def version4(x):
    lock=checklock()
    pred=score(x,joblib.load(V/'frozen.joblib')['hy'],'hy')
    pred=pd.DataFrame(pred)
    pred['hy_deploy']=pred.hy>lock['cuts']['hy']
    return pred
def gate(x,y):
    # A fixed low threshold preserves the original detections, with an independent route for strong peaks.
    return (y.hy.to_numpy()>-1.)|(np.maximum(x.f_a_snr.to_numpy(),x.f_b_snr.to_numpy())>=6.2)
def seeds(a,Y,base,choose):
    """Dominant two peaks, two independent maxima, 1/2 and 2x, 1/yr aliases, four baseline-scale seeds."""
    X,P,r,c=ML.feats(a,Y.T,profiles=True)
    span=np.ptp(a[:,0])*365.25
    peak=X[:,16:18]
    n=len(Y);i=np.arange(n)
    use=choose.astype(int)
    profile=np.where(use[None,:]==1,c,r)
    vmax=(profile>=np.roll(profile,1,axis=0))&(profile>=np.roll(profile,-1,axis=0))
    vmax[0]=profile[0]>profile[1];vmax[-1]=profile[-1]>profile[-2]
    freq=1/P
    mask=np.ones_like(vmax)
    for f in (1/peak[:,0],1/peak[:,1]):
        mask &= np.abs(freq[:,None]-f[None,:])*span>.60
    others=[]
    for j in range(2):
        q=np.where(~mask,-np.inf,np.where(vmax,profile,-1.))
        k=q.argmax(axis=0)
        if np.any(q[k,i]<0):
            k=np.where(q[k,i]<0,np.where(mask,profile,-np.inf).argmax(axis=0),k)
        others.append(P[k])
        mask &= np.abs(freq[:,None]-freq[k][None,:])*span>.60
    fs=1/base
    seeds=np.column_stack([peak,*others,base*.5,base*2,1/(fs+1/365.25),
                  1/np.maximum(np.abs(fs-1/365.25),1/6500),
                  np.tile(np.array([.85,1.30,1.87,2.57])*span,(n,1))])
    ch=np.tile(use[:,None],(1,len(labels)));ch[:,0]=0;ch[:,1]=1
    ch[:,8]=0;ch[:,9]=1;ch[:,10]=0;ch[:,11]=1
    return np.clip(seeds,7.,6500.),ch
def expand(a,Y,base,choose):
    seed,ch=seeds(a,Y,base,choose)
    sol=refine(a,Y,seed,ch)
    sol.update(seed=seed,clean=ch)
    return np.stack([sol[k] for k in fields],axis=-1)
def partition(which):
    if which=='development':return R/'field',R/'science/layout.csv',R/'science/field_pairs.parquet',V/'development_features.parquet'
    if which=='historic':return V/'external/field',V/'external/layout.csv',V/'external/native.parquet',V/'external_features.parquet'
    if which=='fresh':return E/'field',E/'layout.csv',E/'native.parquet',M/'fresh_features.parquet'
    raise ValueError(which)
def worker(sid):
    inds=by[sid]
    d=dat[str(sid)];Y,_=make(rows[str(sid)],d)
    yy=np.array(Y[trial[inds]],order='C')
    assert [digest(y) for y in yy]==expected[inds].tolist()
    a=array(d)
    z=expand(a,yy,central[inds],clean[inds])
    return inds,z
def run(which,jobs):
    global dat,rows,by,trial,central,clean,expected
    field,layout,native,feat=partition(which)
    x=pd.read_parquet(feat)
    old=pd.read_parquet(native,columns=KEYS+['hash'],filters=[('kind','<',2)]).sort_values(KEYS,ignore_index=True)
    assert x[KEYS].equals(old[KEYS]) and len(x)==(100000 if which=='historic' else 200000)
    y=version4(x)
    if which=='historic':
        known=pd.read_parquet(V/'predictions.parquet')
        assert known[KEYS].equals(x[KEYS])
        for k in y:np.testing.assert_allclose(y[k],known[k],atol=1e-12,rtol=1e-12)
    idx=np.where(gate(x,y))[0]
    expected=old['hash'].to_numpy()[idx]
    trial=x.trial.to_numpy()[idx]
    central=y.hy_period.to_numpy()[idx]
    clean=(y.r_clean.to_numpy()[idx]>y.r_raw.to_numpy()[idx]).astype(int)
    assert np.isfinite(central).all()
    start=time.monotonic()
    dat=obs(field);rows={r['source_id']:r for r in read(layout)}
    by=x.iloc[idx].groupby('source_id').indices
    order=sorted(by,key=lambda sid:-len(by[sid])*len(dat[str(sid)]['epochs']['t_ast_yr']))
    print('Routed',which,len(idx),len(by),flush=True)
    build()
    z=np.zeros((len(idx),len(labels),len(fields)),np.float32)
    periods=np.zeros(z.shape[:2],float)
    done=0
    with mp.get_context('fork').Pool(jobs) as pool:
        for j,(ii,v) in enumerate(pool.imap_unordered(worker,order,chunksize=2),1):
            z[ii]=v
            periods[ii]=v[:,:,0]
            done+=len(ii)
            if j in [2,20] or j%200==0 or j==len(by):print('Refined',j,len(by),done,round(time.monotonic()-start,2),flush=True)
    assert done==len(idx) and np.isfinite(z).all() and (periods>=6.99).all()
    np.savez(M/(which+'_orbit.npz'),idx=idx,z=z,period=periods)
    (M/(which+'_receipt.json')).write_text(json.dumps(dict(phase=which,inputs=len(x),routed=done,hosts=len(by),fits=done*len(labels),
        keys=labels,fields=fields,features=filehash(feat),native=filehash(native),orbit=filehash(M/(which+'_orbit.npz'))),indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('phase',choices=['development','historic','fresh'])
    ap.add_argument('--jobs',type=int,default=6)
    opt=ap.parse_args()
    run(opt.phase,opt.jobs)
