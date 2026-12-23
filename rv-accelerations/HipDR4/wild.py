"""Sign-resample same-night residuals, keep a competing set of orbital modes.
All priors on the reference frame and proper motion are redrawn. This is a stress test,
conditional on one model; not a global posterior or a population completeness estimate.
"""
from pathlib import Path
import joint as j
import numpy as np,pandas as pd
import glob,sys,time,os
from assess import quality
def trial(task):
 from types import SimpleNamespace
 row,d,dark,prof=task;b=SimpleNamespace(**row);i=b.source_id
 f,A,y,inv,r,ng,na,ir,rt,W,x=j.setup(i,d,dark=dark)
 Q0,s0,_=np.linalg.svd(inv.T,full_matrices=False);Q=Q0[:,s0>1.e-10*s0[0]]
 if dark:import cdark
 p=j.topars(b)
 seeds=[p]
 for q in prof.sort_values('chi').itertuples():
  if min(abs(q.logP-r0[0]) for r0 in seeds)>.12:
   seeds.append(np.array([q.logP,q.e,q.ph,q.loga,q.i,q.Omega,q.w,q.K]))
   if len(seeds)>=4:break
 seeds=np.array(seeds)
 bins=np.floor(A[:,0]*365.25).astype(int);bins[ir]+=1000000;bins[-4:]=np.arange(4)+2000000
 _,g=np.unique(bins,return_inverse=True)
 res=f.deriv(p)[:,0]
 pred=y+res
 rng=np.random.default_rng(i+int(dark))
 nrep=96 if dark else 40
 y2=pred+rng.choice([-1.,1.],size=(nrep,max(g)+1))[:,g]*res
 y2[:,-4:]=rng.normal(size=(nrep,4))
 draw=[]
 for v in y2:
  ff=cdark.Fit(A,Q,v,j.stars[i]['parallax']) if dark else j.corbit.Fit(A,Q,v)
  opt=ff.opt(seeds,np.log(1.8),np.log(100),40)
  pp=opt[np.argmin(opt[:,8]),:8]
  P=np.exp(pp[0])
  pl=(inv@(v-j.orb(pp,A,None)))[2];md=j.mass((np.exp(pp[3])/pl)**3/P**2,b.M1)
  draw.append([P,pp[1],np.degrees(pp[4]),pp[7],md])
 a=np.array(draw)
 out=dict(source_id=i,hip=b.hip,dark=dark,nrep=nrep,seed_count=len(seeds),bP20=np.mean(abs(np.log(a[:,0]/b.P))<np.log(1.2)),bMass80=np.mean(a[:,4]<80),bMass13=np.mean(a[:,4]<13))
 for col,u in zip(['P','e','i','K','M'],a.T):
  for k,y in zip([16,50,84],np.nanpercentile(u,[16,50,84])):out['b'+col+str(k)]=y
 return out
def run(watch=False,nworker=2):
 j.load();dest=Path('wild');dest.mkdir(exist_ok=True);start=time.time()
 with j.mp.get_context('fork').Pool(nworker) as pool:
  for _ in range(550 if watch else 1):
   for path in sorted(Path('profiles').glob('*.parquet')):
    dst=dest/path.name
    if dst.exists():continue
    u=pd.read_parquet(path);al=j.read_al(['al/'+path.name])
    tasks=[]
    for name,k in [('free','ref'),('dark','dark')]:
     if not len(u):continue
     file=Path('deep')/(path.stem+'_'+k+'.parquet')
     if not file.exists():continue
     z=quality(pd.read_parquet(file)).set_index('source_id',drop=False)
     for i,pp in u[u.model==name].groupby('source_id'):
      if name=='free' and not (z.at[i,'joint'] and pp.gap_profile.iloc[0]>=9 and pp.improve.iloc[0]<=4):continue
      row=z.loc[i].to_dict();row['source_id']=int(i);row['hip']=int(z.at[i,'hip'])
      tasks.append((row,al[i],name=='dark',pp))
    q=pd.DataFrame(list(pool.imap_unordered(trial,tasks)))
    q.to_parquet(dst.with_suffix('.part'),index=False);os.replace(dst.with_suffix('.part'),dst)
    print(path.stem,len(tasks),round(time.time()-start,1),time.ctime(),flush=True)
   if watch:time.sleep(5)
if __name__=='__main__':run('watch' in sys.argv)
