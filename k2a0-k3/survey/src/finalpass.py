"""Extended convergence audit for the few remaining unresolved AL and RV optimizations."""
from retry import *
import retry,model
def finalfit(self,start=None,ref=None,maxeval=140):
 sol=longer(self,start,ref,maxeval)
 if sol.ok:return sol
 def extended(*args,**kw):
    kw['x_scale']='jac'
    kw['diff_step']=1.e-6
    return least_squares(*args,**kw)
 model.least_squares=extended
 try:alt=prior_fit(self,sol.z,ref,6500)
 finally:model.least_squares=least_squares
 return alt if alt.rss<=sol.rss*(1+1.e-5) or self.nr else sol
def final(s):
 sid=int(s)
 r=stars[sid];v=visits[sid];u=attempts[s]
 a=u.get('al') or read('al',sid)
 out=dict(source_id=s)
 if not (a['k2_ok'] and a['k3_ok']):
    alt=astrometry(r,v)
    if alt['k2_ok'] and alt['k3_ok']:
        a=alt
        out.update(al=a,dynamics=dynamics(r,a),stress=inspect(r,v,a) if a['bic']>15 or r.deltaBIC>20 else None,deep=deep(r,v,a) if a['bic']>15 else None)
    else:out['last_failed']=[alt['k2_ok'],alt['k3_ok'],alt['bic']]
 out['joint']=velocity(r,v,velocities.get(sid),a)
 print(s,'AL',a['k2_ok'],a['k3_ok'],a['bic'],'RV',out['joint']['rv_status'],time.ctime())
 return out
if __name__=='__main__':
 side=int(os.environ['SIDE'])
 x=pd.read_csv('input/sample.csv')
 stars={r.source_id:r for r in x[x.side==side].itertuples()}
 visits=dict(list(pd.concat([pd.read_pickle('work/'+s+'.pkl') for s in ['pilot','survey']]).groupby('source_id')))
 velocities=readrv()
 with gzip.open('output/retry%d.json.gz'%side) as f:attempts=json.load(f)
 sel=[s for s,u in attempts.items() if 'failed_again' in u or u.get('joint',{}).get('rv_status')=='review']
 Model.fit=finalfit
 print('Final convergence check',sel,time.ctime())
 with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:rows=pool.map(final,sel,chunksize=1)
 with gzip.open('output/final%d.json.gz'%side,'wt') as f:json.dump({r['source_id']:r for r in rows},f,default=stringify,allow_nan=False)
