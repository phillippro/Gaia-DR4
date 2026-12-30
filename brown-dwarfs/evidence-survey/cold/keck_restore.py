"""Verify reproducibility and recover prior coordinates for the first Keck runs."""
from keck_direct import *
def restore(b,r):
    name=f'core_std_main_equal_{b}_{r}'
    seed=nam('publicKeck_'+name)
    x,info=rad.cube('w12','std',17,r,seed,20)
    obj=Photo('w12','std')
    U,a,adj,lp=choose(obj,x,seed+2,19,b,'equal')
    act,host=OPS[b]
    with np.load(RAW/(name+'.npz'))as v:
        assert np.array_equal(x['it'],v['origin_ix'])
        for tag in ('A','B','m1','m2'):
            if tag in a:assert np.array_equal(a[tag],v[tag])
        # Include the largest likelihood ratios in the check.
        ii=list(range(30))+list(np.argsort(v['ln']+v['ls15']+v['raw'])[-45:])
        params={k:z[ii]for k,z in a.items()}
        z,q=vl.project(obj,U[ii],None,params,act,host)
        z['ln']+=rad.LOG_ANGLE-x['ref'][ii]-adj[ii]
        er=max(np.max(abs(z[k]-v[k][ii]))for k in z)
        assert er<1.e-6
    out=RAW/'coords';out.mkdir(exist_ok=True)
    np.save(out/(name+'.npy'),U)
    print(name,lp,er,flush=True)
    fd=BASE/'verify';fd.mkdir(exist_ok=True)
    write(fd/(name+'.csv'),[dict(name=name,seed=seed,verified=len(ii),error=er)])
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    options=sys.argv[1].split(',')
    restore(options[i%len(options)],i//len(options))
