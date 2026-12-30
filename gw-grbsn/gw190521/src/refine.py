"""Replace SMC time bins by all ZTF epochs and the 12 individual G transits.
A dense gap grid is a separate diagnostic. It never contributes to the likelihood.
"""
import argparse,time
from binaries import *
from smc import path_for
def gap_grid(ev,n=160):
    t=ev.t[:ev.m];left=t[t<35].max();right=t[t>35].min()
    return np.linspace(left,right,n+1)
def refine(key,tol=.00015,extra=160,strict=False):
    # A fresh sampling run supersedes the compact distributed particles.
    source = path_for(key)
    if not source.exists():
        source = DATA / 'particles' / source.name
    a=np.load(source, allow_pickle=False)
    assert a['beta']==1.
    wide=key.startswith('wide')
    joint='joint_' in key
    ev=Event('base' if (wide or joint) else key.rsplit('_',1)[0])
    nd=Nodes(ev)
    x=a['x'];p=physical(x,wide)
    u,inv=np.unique(p,axis=0,return_inverse=True)
    t=nd.t
    gap=gap_grid(ev,extra)
    print('refine',key,'N',len(x),'unique',len(u),'nodes',len(t),'tol',tol,flush=True)
    out=RES/('curves_'+key+('_strict' if strict else '')+'.npz')
    n=len(u)
    t0=time.perf_counter()
    parts=[]
    for j in range(0,n,128):
        patch=ROOT/'tmp'/('refine_'+key+'_'+str(j)+'_'+str(tol)+'_'+str(extra)+'.npz')
        if patch.exists():
            with np.load(patch) as b:
                assert np.allclose(b['p'],u[j:j+128],rtol=1.e-12,atol=1.e-12)
                vals=b['v']
        else:
            vals=mag(u[j:j+128],np.r_[t,gap],tol)
            bad=(np.min(vals,axis=1)<.999)|(~np.isfinite(vals).all(axis=1))
            if bad.any():vals[bad]=mag(u[j:j+128][bad],np.r_[t,gap],tol*.025)
            assert np.isfinite(vals).all() and vals.min()>.999,(vals.min(),key,j)
            temp=patch.with_suffix('.new.npz')
            np.savez_compressed(temp,p=u[j:j+128],v=vals)
            temp.replace(patch)
        parts.append(vals)
        print(key,j,len(vals),'seconds',round(time.perf_counter()-t0,2),flush=True)
    v=np.vstack(parts)[inv]-1.
    base=nd.collapse(v[:,:len(t)])
    h=base*spectrum(alpha(x))[:,nd.bi]
    q,z,k=nd.stat(h,False)
    train=integrate(q,z,1.1)[0]
    ll=integrate(q+k*k,z+k*ev.Y,1.1)[0] if joint else train
    delta=ll-a['ll']
    maxobs=v[:,:ev.m].max(axis=1)
    peak=v[:,len(t):]
    ratio=peak.max(axis=1)/maxobs
    r2=peak[:,::2].max(axis=1)/maxobs
    r4=peak[:,::4].max(axis=1)/maxobs
    j=np.argmax(peak,axis=1)
    print('weights',np.quantile(delta,[0,.1,.5,.9,1]),'ESS',np.exp(2*logsumexp(delta)-logsumexp(2*delta)))
    tmp=ROOT/'tmp'/out.name
    np.savez_compressed(tmp,x=x,baseline=base,full=v[:,:len(t)],ll=train,coarse=a['ll'],gap=gap,
        ratio=ratio,ratio2=r2,ratio4=r4,where=gap[j],maxobs=maxobs,delta=delta,tol=tol,lnz=a['lnz'],parent=a['parent'])
    tmp.replace(out)
    print('wrote',out,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('key')
    parser.add_argument('--tol',type=float,default=.00015)
    parser.add_argument('--nodes',type=int,default=160)
    parser.add_argument('--strict',action='store_true')
    p=parser.parse_args()
    refine(p.key,p.tol,p.nodes,p.strict)
