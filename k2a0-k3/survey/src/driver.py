from pathlib import Path
import os,sys,time,json,traceback
from multiprocessing import Pool
from search import *
import reduce
def stringify(x):
 if isinstance(x,np.generic):return x.item()
 raise ValueError(str(x))
def one(sid):
 sid=int(sid)
 dst=dest/(str(sid)+'.json')
 if dst.exists():return 'cached'
 t0=time.time()
 try:
    r=stars[sid];v=visits[sid]
    if mode=='al':q=astrometry(r,v)
    else:
        a=json.loads((Path('work/al')/(str(sid)+'.json')).read_text())
        if mode=='joint':q=velocity(r,v,velocities.get(sid),a)
        elif mode=='dynamics':q=dynamics(r,a)
        elif mode=='deep':q=deep(r,v,a)
    q.update(source_id=str(sid),runtime=time.time()-t0)
    p=dst.with_suffix('.tmp')
    p.write_text(json.dumps(q,default=stringify,allow_nan=False))
    p.replace(dst)
    return 'ok'
 except Exception:
    s=traceback.format_exc()
    print('ERROR',sid,s,flush=True)
    dst.with_suffix('.error').write_text(s)
    return 'error'
if __name__=='__main__':
 mode=sys.argv[1];tags=sys.argv[2:]
 side=int(os.environ['SIDE']);cpus=int(os.environ['SLURM_CPUS_PER_TASK'])
 x=pd.read_csv('input/sample.csv')
 x=x[x.side==side]
 stars={r.source_id:r for r in x.itertuples()}
 dest=Path('work')/mode;dest.mkdir(exist_ok=True)
 if mode=='joint':
    from follow import velocity,readrv
    velocities=readrv()
 if mode=='dynamics':from follow import dynamics
 if mode=='deep':from follow import deep
 for tag in tags:
    if not Path('work/'+tag+'.pkl').is_file():reduce.run(tag)
    visits=dict(list(pd.read_pickle('work/'+tag+'.pkl').groupby('source_id')))
    ids=list(map(int,Path('raw/'+tag+'.ids').read_text().split()))
    assert set(ids)<=set(stars)
    if mode=='deep':ids=[s for s in ids if json.loads((Path('work/al')/(str(s)+'.json')).read_text())['bic']>15]
    print('Running',mode,tag,len(ids),'cores',cpus,time.ctime())
    t=time.time();counts={}
    with Pool(cpus) as pool:
        for i,s in enumerate(pool.imap_unordered(one,ids),1):
            counts[s]=counts.get(s,0)+1
            if i in (1,4,8,len(ids)) or i%40==0:print(tag,i,counts,round(time.time()-t,2),'s',time.ctime())
            if counts.get('error',0)>=5 and not counts.get('ok',0):raise RuntimeError('repeated failures')
    if counts.get('error',0):raise RuntimeError(str(counts))

