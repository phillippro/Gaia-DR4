from model import *
import time,sys
from nautilus import Sampler
def run(star,kind,light,seed,nlive,eff):
    label=f'{star}{kind}_{light}_{seed}'
    model=Model(star,kind,light)
    start=time.time()
    samp=Sampler(lambda x:x,model,n_dim=model.ndim,n_live=nlive,n_batch=512,
        n_networks=int(os.environ.get('NNET','2')),vectorized=True,seed=seed,resume=False)
    ok=samp.run(n_eff=eff,f_live=.01,verbose=bool(os.getenv('PROGRESS')),discard_exploration=True)
    u,lw,ll=samp.posterior()
    print(label,ok,samp.n_like,samp.n_eff,samp.log_z,'time',time.time()-start,flush=True)
    assert ok and np.isfinite(samp.log_z)
    np.savez_compressed('runs/'+label+'.npz',u=u[lw>-36],lw=lw[lw>-36],ll=ll[lw>-36],z=samp.log_z,ess=samp.n_eff,ncall=samp.n_like,nlive=nlive)
if __name__=='__main__':
    s,k,l,j,n,e=sys.argv[1:]
    run(int(s),k,l,int(j),int(n),int(e))
