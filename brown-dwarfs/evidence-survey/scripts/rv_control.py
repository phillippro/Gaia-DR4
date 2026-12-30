"""Short B velocity schedules, propagated from the past orbit fits.
No planet or satellite is fitted to any future information.
"""
import os,sys,csv,time
import numpy as np
job=int(os.environ['SLURM_ARRAY_TASK_ID'])
sample,planet=divmod(job,2);suffix='test' if sys.argv[1]=='test' else 'run'
if sample==2:os.environ['BD_LINKS']='flex'
from trajectory import direct,rebound
from draws import Model,load,predict,D,resamp,ess,list_results
def main():
    start=time.perf_counter()
    k='206893'
    folder=['main','slice',None,'mapfit_archive206_adapt'][sample]
    if sample==2:
        from replaced import replace,directory
        m=Model(k,data=replace())
        folder=directory(k,'bracket',planet)
    else:m=Model(k)
    with (D/'inputs'/'sum_extended.csv').open()as fp:
        rows=[r for r in csv.DictReader(fp)if r['hd']==k and r['program']=='mix3'][:11]
    t=np.array([float(r['bmjd'])for r in rows])
    assert len(t)==11 and np.all(np.diff(t)>0.)
    X,M,w,z,Z,E=load(k,planet,[folder])
    n=32 if suffix=='test'else 2048
    seed=684099+job*2141
    print(folder,len(Z),len(w),ess(w),n,flush=True)
    ix=resamp(w,n,np.random.default_rng(seed))
    h='A' if planet else ''
    x=X[ix,:16+planet*7]
    kepler=predict(m,x,h,t)[2][:,:,2]
    fitted=np.full_like(kepler,np.nan)
    repeated=[]
    for j,a in enumerate(x):
        try:
            y=direct(m,a,h,t,eps=1.e-9)[2][:,2]
            if j<8:
                u=direct(m,a,h,t,eps=1.e-11)[2][:,2]
                repeated.append(max(abs(y-u)))
        except (rebound.Encounter,rebound.Escape):
            continue
        fitted[j]=y
        if j%512==511:print(j+1,round(time.perf_counter()-start,1),flush=True)
    ok=np.isfinite(fitted).all(1)
    assert ok.sum()>.99*n and max(repeated)<1.e-4
    # Save a reduced read-only record. The first eight input orbits allow
    # independent spot checks without the complete posterior banks.
    path=D/'tables'/'hostlimits'/f'rv_{suffix}_{job}.npz'
    np.savez_compressed(path,task=job,seed=seed,folder=folder,index=ix,mean_anomaly_epoch=m.ref,
             osculation=m.t0,version=rebound.__version__,walkers=len(Z),ess=ess(w),epochs=t,
             states=x[:8],direct=fitted,kepler=kepler,check=np.array(repeated))
    print(str(path.name),path.stat().st_size,ok.sum(),max(repeated),round(time.perf_counter()-start,1),flush=True)
if __name__=='__main__':main()
