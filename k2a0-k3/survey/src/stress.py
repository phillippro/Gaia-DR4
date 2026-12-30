"""Sensitivity to scan nuisance models, moving gates and unevenly sampled time blocks."""
from model import *
import json,time,os,traceback
from pathlib import Path
from multiprocessing import Pool
def inspect(r,v,a):
 # Compare an expanded calibration against the baseline. Fit same candidate mode.
 base=Model(r,v)
 w=Model(r,v,mode='free')
 ang=v.a.values
 g=v.gate.values
 offset=[np.ones(len(g))]
 for j in [2,7,8]:offset.extend([np.sin(j*ang),np.cos(j*ang)])
 ref=int(v.gate.mode().iat[0])
 offset.extend([np.asarray(g==alt,dtype=float) for alt in sorted(set(g)) if alt!=ref and np.sum(g==alt)>=4])
 H=np.column_stack(offset)
 # Do not allow a saturated design on a sparsely sampled source.
 expanded={}
 if len(v)-w.base.shape[1]-H.shape[1]-21>=10:
    w.base=np.column_stack((w.base,H))
    b=w.fit(np.array(a['k2_z']),maxeval=220)
    d=w.fit(np.array(a['k3_z']),maxeval=220)
    expanded=dict(extra_bic=delta(w,b,d),extra_P=d.els[-1,0],extra_ok=b.ok and d.ok and d.rank==w.base.shape[1]+12)
 # Conditional prediction, holding out groups of adjacent calendar days.
 # Seed parameters were estimated on all observations. This is not an independent discovery trial.
 v=v.copy()
 mu,sd,_=calib(r,v)
 v['y']-=np.column_stack([f(k*ang) for k in (4,6) for f in (np.sin,np.cos)])@mu
 fold=np.floor((v.t.values-v.t.min())/30).astype(int)%5
 rows=[]
 for k in range(5):
    take=fold!=k
    if take.sum()<38 or (~take).sum()<3:continue
    m=Model(r,v[take],mode='plain')
    h=Model(r,v[~take],mode='plain')
    m.span=h.span=base.span
    m.pmax=h.pmax=base.pmax
    m.lo,m.hi=base.lo,base.hi
    b=m.fit(np.array(a['k2_z']),maxeval=260)
    d=m.fit(np.array(a['k3_z']),maxeval=260)
    e0=h.y-h.design(b.z)@b.beta
    e1=h.y-h.design(d.z)@d.beta
    rows.append(dict(k=k,n=len(e0),ok=b.ok and d.ok,rss0=e0@e0,rss1=e1@e1,period=d.els[-1,0]))
 good=[f for f in rows if f['ok']]
 out=dict(**expanded,folds=rows,folds_ok=len(good),folds_better=sum(f['rss1']<f['rss0'] for f in good))
 if good:
    out.update(pred_ratio=sum(f['rss1'] for f in good)/sum(f['rss0'] for f in good),
               period_drift=max(abs(f['period']/a['bestP']-1.) for f in good))
 return out
def run(sid):
 path=Path('work/stress')/(str(sid)+'.json')
 if path.exists():return
 a=json.loads((Path('work/al')/path.name).read_text())
 data=inspect(stars[sid],visits[sid],a)
 data['source_id']=str(sid)
 tmp=path.with_suffix('.tmp')
 tmp.write_text(json.dumps(data,default=lambda v:v.item(),allow_nan=False))
 tmp.replace(path)
if __name__=='__main__':
 x=pd.read_csv('input/sample.csv')
 stars={r.source_id:r for r in x[x.side==int(os.environ['SIDE'])].itertuples()}
 visits=dict(list(pd.concat([pd.read_pickle('work/'+s+'.pkl') for s in ['pilot','survey']]).groupby('source_id')))
 sel=[]
 for sid,r in stars.items():
    a=json.loads(Path('work/al/'+str(sid)+'.json').read_text())
    if r.deltaBIC>20 or a['bic']>15:sel.append(sid)
 Path('work/stress').mkdir(exist_ok=True)
 print('Stress testing',len(sel),time.ctime())
 with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:pool.map(run,sel,chunksize=1)
 print('Completed',len(sel),time.ctime())
