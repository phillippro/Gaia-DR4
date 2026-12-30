"""Retry unfinished optimizations without overwriting the first fit ledger."""
import time,json,os,gzip,traceback
from pathlib import Path
from multiprocessing import Pool
from follow import *
from stress import inspect
from driver import stringify
from scipy.optimize import least_squares
import model
# Preserve solver tolerances and bounds. Use Jacobian scaling and allow
# additional evaluations only after the original optimization hits its cap.
prior_fit=Model.fit
def longer(self,start=None,ref=None,maxeval=140):
 sol=prior_fit(self,start,ref,maxeval)
 if sol.ok:return sol
 def scaled(*args,**kw):
    kw['x_scale']='jac'
    return least_squares(*args,**kw)
 model.least_squares=scaled
 try:alt=prior_fit(self,sol.z,ref,1400)
 finally:model.least_squares=least_squares
 return alt if alt.rss<=sol.rss*(1+1.e-6) or self.nr else sol

def ext(r,v,a):
 m=Model(r,v)
 b=m.fit(np.array(a['k2_z']),maxeval=320)
 best=[]
 m.pmax=6000
 for P0 in [a['bestP'],1750,2300,3500,5200]:
    for e in [.35,.85]:
        # Fit an extended, local low-frequency range only. Do not re-use its BIC as a discovery cut.
        z=np.r_[b.z,m.span/P0,e,a['phase3']]
        d=m.fit(z,maxeval=450)
        best.append(dict(p=d.els[-1,0],e=d.els[-1,1],bic=delta(m,b,d),amp=amp(d),ok=d.ok))
 return sorted(best,key=lambda f:f['bic'],reverse=True)
def worker(sid):
 dest=Path('work/retry')/(str(sid)+'.json')
 if dest.exists():return
 r=stars[sid];v=visits[sid]
 a=read('al',sid);j=read('joint',sid)
 data=dict(source_id=str(sid))
 if not (a['k2_ok'] and a['k3_ok']):
    alt=astrometry(r,v)
    if alt['k2_ok'] and alt['k3_ok']:
        a=alt
        data['al']=a
        data['dynamics']=dynamics(r,a)
        data['deep']=deep(r,v,a) if a['bic']>15 else None
        data['stress']=inspect(r,v,a) if a['bic']>15 or r.deltaBIC>20 else None
    else:data['failed_again']=[alt['k2_ok'],alt['k3_ok'],alt['bic']]
 if 'al' in data or j['rv_status']=='review':
    data['joint']=velocity(r,v,velocities.get(sid),a)
 if a['bic']>15 and (a['bestP']>1300 or sid==6423735473686817664):
    data['extended']=ext(r,v,a)
 tmp=dest.with_suffix('.tmp')
 tmp.write_text(json.dumps(data,default=stringify,allow_nan=False))
 tmp.replace(dest)
def read(mode,s):
 return json.loads(Path('work/'+mode+'/'+str(s)+'.json').read_text())
if __name__=='__main__':
 side=int(os.environ['SIDE'])
 x=pd.read_csv('input/sample.csv')
 stars={r.source_id:r for r in x[x.side==side].itertuples()}
 visits=dict(list(pd.concat([pd.read_pickle('work/'+s+'.pkl') for s in ['pilot','survey']]).groupby('source_id')))
 velocities=readrv()
 sel=[]
 for sid,r in stars.items():
    a=read('al',sid);j=read('joint',sid)
    if not a['k2_ok'] or not a['k3_ok'] or j['rv_status']=='review' or (a['bestP']>1300 and a['bic']>15) or sid==6423735473686817664:sel.append(sid)
 print('Retry',len(sel),time.ctime())
 Path('work/retry').mkdir(exist_ok=True)
 Model.fit=longer
 t=time.time()
 with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:
    for i,v in enumerate(pool.imap_unordered(worker,sel),1):
        if i%20==0 or i==len(sel):print('retry',i,time.time()-t,time.ctime())
 out={str(s):read('retry',s) for s in sel}
 print('New AL convergences',sum('al' in d for d in out.values()),'unresolved',sum('failed_again' in d for d in out.values()))
 with gzip.open('output/retry%d.json.gz'%side,'wt') as f:json.dump(out,f,allow_nan=False)
