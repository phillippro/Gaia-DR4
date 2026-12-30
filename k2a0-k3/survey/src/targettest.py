"""Independent fresh projected nulls for the family-level 23.94-day trigger."""
from search import *
from pathlib import Path
import json,time,os
from multiprocessing import Pool
from retry import longer
from driver import stringify
from stress import inspect
sid=2907602738096182784
r=next(x for x in pd.read_csv('input/sample.csv').itertuples() if x.source_id==sid)
v=pd.read_pickle('work/pilot.pkl')
v=v[v.source_id==sid]
assert len(v)==106
a=json.loads(Path('work/al/'+str(sid)+'.json').read_text())
def simulate(args):
 seed,kind,n=args
 rng=np.random.default_rng(seed)
 k=0
 for i in range(0,n,192):
    w=min(n-i,192)
    if kind=='day':
        y=R[:,None]*rng.choice([-1.,1.],size=(g.max()+1,w))[g]
    else:y=rng.normal(size=(len(R),w))
    y-=q@(q.T@y)
    y/=np.linalg.norm(y,axis=0)
    score=np.square((B@y.astype('f')).reshape(-1,4,w)).sum(1).max(0)
    k+=np.sum(score>=peak)
 return int(k)
if __name__=='__main__':
 Model.fit=longer
 out={'source_id':str(sid),'robust':inspect(r,v,a)}
 print('Folds',out['robust'],time.ctime())
 for mode in ['control','free']:
    m=Model(r,v,mode=mode)
    b=m.baseline()
    q,els,U=library(m,b)
    B=U.reshape(-1,m.n)
    res=b.R-q@(q.T@b.R)
    power=np.square((B@(res/np.linalg.norm(res)).astype('f')).reshape(-1,4)).sum(1)
    peak=power.max();period=els[power.argmax(),0]
    R=res/np.sqrt(np.maximum(.05,1-(q*q).sum(1)))
    _,g=np.unique(np.floor(m.t),return_inverse=True)
    stats=dict(peak=peak,period=period)
    print('Start',mode,peak,period,time.ctime())
    with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:
        for j,kind in enumerate(['day','white']):
            N=524287 if kind=='day' else 131071
            counts=pool.map(simulate,[(sid+14200+100*j+k,kind,(N+31-k)//32) for k in range(32)],chunksize=1)
            stats[kind]={'N':N,'exceed':sum(counts),'family_proxy':min(1.,1102*(1+sum(counts))/(1+N))}
            print(mode,kind,stats[kind],time.ctime())
    out[mode]=stats
 Path('output/targettest.json').write_text(json.dumps(out,default=stringify,indent=2))
