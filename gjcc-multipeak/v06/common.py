from pathlib import Path
import os,sys,time,hashlib,json,argparse,multiprocessing as mp
for n in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[n]='1'
D=Path(__file__).resolve().parent;R=D.parent;M=R/'multi';E=D/'external'
sys.path.insert(0,str(M))
import bench as base
import learn as v5
from peaks import obs,read,array,digest,make,np,pd,joblib,KEYS,version4,gate,seeds,fields,expand,filehash,partition,labels,proposal
import arc
def extra_worker(sid):
    d=data[str(sid)]
    y,_=make(rows[str(sid)],d);i=pos[sid];a=array(d)
    y=y[trial[i]]
    assert hashes[i].tolist()==[digest(b) for b in y]
    return i,arc.features(a,y)
def arc_archive(which,jobs):
    global rows,data,trial,pos,hashes
    field,layout,native,feat=partition(which)
    t=pd.read_parquet(native,columns=KEYS+['hash'],filters=[('kind','<',2)]).sort_values(KEYS,ignore_index=True)
    assert t[KEYS].equals(pd.read_parquet(feat,columns=KEYS))
    data=obs(field);rows={r['source_id']:r for r in read(layout)}
    pos=t.groupby('source_id').indices;trial=t.trial.to_numpy();hashes=t['hash'].to_numpy()
    with mp.get_context('fork').Pool(jobs) as pool:
        vals=list(pool.imap_unordered(extra_worker,pos,chunksize=8))
    vv={k:np.empty(len(t),dtype=np.float32) for k in vals[0][1]}
    for i,f in vals:
        for k in vv:vv[k][i]=f[k]
    z=pd.DataFrame(vv)
    a=pd.concat([t[KEYS],z],axis=1)
    assert np.isfinite(z.to_numpy()).all() and len(a)==len(t)
    a.to_parquet(D/(which+'_arcs.parquet'),index=False,compression='zstd')
    print('Polynomial AL diagnostics',which,z.shape)
def archive(which):
    x,ii,z,pp=v5.load(which)
    aug=pd.read_parquet(D/(which+'_arcs.parquet'))
    assert aug[KEYS].equals(x[KEYS])
    truth=pd.read_parquet(partition(which)[2],columns=KEYS+['P','positive','oo','region','noise','g_bin','m_bin','p_bin','e','hash','oo_period'],filters=[('kind','<',2)]).sort_values(KEYS,ignore_index=True)
    assert truth[KEYS].equals(x[KEYS])
    return x,ii,z,pp,aug.drop(columns=KEYS),truth
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['development','historic','fresh']);p.add_argument('--jobs',type=int,default=3)
    a=p.parse_args();arc_archive(a.phase,a.jobs)
