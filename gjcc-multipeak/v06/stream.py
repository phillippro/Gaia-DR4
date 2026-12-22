"""Predict per block as native rows finish. Read observable diagnostics and checksums only. No unblinded analysis here."""
from rank import *
from base import combine
from features import NATIVE
import orbits,refine
import pyarrow.parquet as pq
import pyarrow as pa
from collections import defaultdict
folder=D/'_native';sink=D/'_blind';hashes=KEYS+['hash','ml','ml_period']+NATIVE
def primary(sid):
    y,_=make(rows[sid],data[sid]);n=int(rows[sid]['n_geom'])*4
    y=y[:n]
    vals=proposal(data[sid],y,ml4)
    j=arc.features(array(data[sid]),y)
    part=dict(source_id=np.full(n,int(sid),dtype='int64'),trial=np.arange(n,dtype='int32'),check=np.asarray([digest(v) for v in y],dtype='S64'),**vals)
    return part,j
def secondary(task):
    sid,ix,p,channel=task
    y,_=make(rows[sid],data[sid])
    y=np.ascontiguousarray(y[ix])
    z=expand(array(data[sid]),y,p,channel)
    return z.astype(np.float32),z[:,:,0]
def batch(sids,pool,m):
    q=list(pool.imap(primary,sids,chunksize=1))
    def frame(j):
        return pd.DataFrame({k:np.concatenate([a[j][k] for a in q]) for k in q[0][j]})
    first=frame(0);j=frame(1);del q
    tab=pa.concat_tables([pq.read_table(folder/(sid+'.parquet'),columns=hashes,use_threads=False) for sid in sids])
    check=tab.to_pandas(use_threads=False)
    x=combine(first,check)
    assert np.isfinite(j.to_numpy()).all()
    p=version4(x)
    idx=np.flatnonzero(gate(x,p))
    sub=x.iloc[idx]
    batch=[]
    for source,u in sub.groupby('source_id',sort=False):
        i=u.index.to_numpy()
        batch.append((str(source),u.trial.to_numpy(),p.hy_period.to_numpy()[i],(p.r_clean.to_numpy()[i]>p.r_raw.to_numpy()[i]).astype(int)))
    assert np.array_equal(np.concatenate([u.index.to_numpy() for _,u in sub.groupby('source_id',sort=False)]),idx)
    extra=list(pool.imap(secondary,batch,chunksize=1))
    if extra:
        z=np.concatenate([a for a,_ in extra]);pp=np.concatenate([b for _,b in extra]);del extra
    else:
        z=np.empty((0,len(labels),len(fields)),dtype=np.float32)
        pp=np.empty((0,len(labels)),dtype=float)
    pred,period,votes,rank6=apply(m,x,idx,z,pp,j,True)
    pred['v5_peak']=pred.v5_peak.astype('int64')
    assert np.array_equal(pred.v6_period.to_numpy(),period[np.arange(len(x)),rank6.argmax(1)])
    # Retain all candidate periods, aggregated scores and distinct top 5 for both algorithms.
    vals=pd.concat([x[KEYS],pred,pd.DataFrame(period,columns=base.Pcols)],axis=1)
    for tag,sc in [('v5',votes),('v6',rank6)]:
        ranks=base.top_different(period,sc,5)
        assert np.array_equal(ranks[:,0],pred[tag+'_period'].to_numpy())
        for k in range(1,5):vals[tag+'_p'+str(k+1)]=ranks[:,k]
    return vals
def run(jobs):
    global data,rows,ml4
    m=load()
    data=obs(E/'field');rows={r['source_id']:r for r in read(E/'layout.csv')}
    ml4=joblib.load(R/'mixed/mixed.joblib');orbits.build();refine.build()
    sink.mkdir(exist_ok=True)
    tags={str(k.relative_to(R)):filehash(k) for k in [D/'lock.json',D/'stream.py',E/'layout.csv',E/'field/SB.json.gz',M/'base.py']}
    meta=sink/'provenance.json'
    if meta.exists():assert tags==json.loads(meta.read_text())
    else:meta.write_text(json.dumps(tags,indent=2))
    pending=set(rows);parts=[]
    for path in sorted(sink.glob('block*.json')):
        z=json.loads(path.read_text())
        assert set(z['sids'])<=pending and filehash(path.with_suffix('.parquet'))==z['sha']
        parts.append(z);pending.difference_update(z['sids'])
    start=time.monotonic()
    with mp.get_context('fork').Pool(jobs) as pool:
        while pending:
            ready=sorted([s for s in pending if (folder/(s+'.parquet')).exists()],key=int)
            sids=[];count=0
            for s in ready:
                sids.append(s);count+=4*int(rows[s]['n_geom'])
                if count>=20000:break
            if count<20000 and len(sids)<len(pending):
                time.sleep(6);continue
            out=batch(sids,pool,m)
            assert len(out)==count and not out.duplicated(KEYS).any()
            file=sink/('block%04d.parquet'%len(parts))
            out.to_parquet(file,index=False,compression='zstd')
            part=dict(sids=sids,n=len(out),multi=int(out.multi.sum()),sha=filehash(file),name=file.name)
            tmp=file.with_suffix('.tmp')
            tmp.write_text(json.dumps(part));tmp.replace(file.with_suffix('.json'))
            parts.append(part);pending.difference_update(sids)
            print('Committed block',len(parts),sum(a['n'] for a in parts),'inputs, remaining hosts',len(pending),round(time.monotonic()-start,1),flush=True)
    assert sum(a['n'] for a in parts)==2000000
    dst=D/'predictions.parquet'
    with pq.ParquetWriter(dst.with_suffix('.tmp'),pq.read_schema(sink/parts[0]['name']),compression='zstd') as w:
        for p in parts:w.write_table(pq.read_table(sink/p['name'],use_threads=False))
    dst.with_suffix('.tmp').replace(dst)
    rec=dict(sha=filehash(dst),model=filehash(D/'lock.json'),n=2000000,routed=sum(a['multi'] for a in parts),hosts=len(rows),inputs=tags,blocks=parts)
    tmp=D/'committed.tmp';tmp.write_text(json.dumps(rec,indent=1));tmp.replace(D/'committed.json')
    print('Predictions frozen',rec['sha'],rec['routed'])
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--jobs',type=int,default=2)
    run(cli.parse_args().jobs)
