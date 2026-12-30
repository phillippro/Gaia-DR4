"""For each Gaia information level, average the H/K companion
spectroscopy over each separately fitted physical hypothesis."""
from compressed import *
from draws import *
import field_companion as fc
from moon_cells import reduced
def measure(mode,r,check=False):
    token='archive206.adapt';m=model(token,mode,r)
    folder=token_name(token,mode)
    t,ext=fc.info(m.k)
    rows=[]
    for j,h in enumerate(HOSTS):
        p,z=list(list_results(m.k,j,[folder]))[r]
        assert (int(z['seed'])//100000)%10==r
        with np.load(p) as f:
            sel=f['lw']>-32.
            X=f['x'][sel];W=probability(f['lw'][sel])
            Q=f['meta'][sel]
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(m.ptr,.4 if j else 0.)
        err=abs(m.batch(X[-30:],h)[1][:,21]-Q[-30:,21]).max()
        assert err<1.e-5
        if check:
            i=resamp(W,512,np.random.default_rng(83907+j))
            X=X[i];W=np.ones(len(i))/len(i);Q=Q[i]
        active=fc.sky(m,X,j,t)
        V,delta=reduced(m.k,len(X),t,ext,active,True)
        assert delta<.001
        for tag,u in V.items():
            ell=logsumexp(u+np.log(W));s=probability(u+np.log(W))
            row=dict(hd=m.k,mode=mode,rep=r,j=j,h=h or '0',label=tag,logchange=ell,seed=z['seed'],N=len(X),
                     ess=ess(s),peak=max(s),quad=delta,old_err=err)
            if 'B' in h:
                o=orbit_values(X,Q,h,m.nw,h.index('B'))
                fc.quantiles(o,s,row,'B_')
            rows.append(row)
        print(mode,r,h,len(X),delta,flush=True)
    write(('cspectest_' if check else 'cspec_')+mode+'_'+str(r),rows)
if __name__=='__main__':
    v=sys.argv[2].split(',')
    r,i=divmod(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),len(v))
    measure(v[i],r,sys.argv[1]=='test')
