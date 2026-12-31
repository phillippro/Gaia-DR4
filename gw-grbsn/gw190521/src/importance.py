"""Fresh importance samples for the binary models using one shared, broad prior.

The proposal can depend on any pilot information, including the omitted visit.
Its density enters every integral. These draws have no genealogical weights or
chain normalization. The fine calculation uses unequal-probability sampling
and inverse inclusion weights. Replaying the posterior uses only NumPy/SciPy.
"""
from binaries import *
from shapes_local import proposal_draw
from scipy.special import softmax
from scipy.optimize import brentq
from prediction import ess,quadrature,quant
from refine import gap_grid
import argparse,time
PFILE=DATA/'binary_mixture.npz'
DIM=7
RANGES=np.array([[0.,1.],[0.,1.],[0.,1.3/1.5],[0.,1.],
 [np.log(10.)/np.log(20000.),np.log(2400.)/np.log(20000.)],
 [np.log(2.)/np.log(500./3.),np.log(160./3.)/np.log(500./3.)],[0.,1.]])
VOLUME=np.prod(RANGES[:,1]-RANGES[:,0])
def wide_unit(x):
    return RANGES[:,0]+x[:,:DIM]*(RANGES[:,1]-RANGES[:,0])
def allowed(x):return ((x>=RANGES[:,0])&(x<=RANGES[:,1])).all(axis=1)
def mixture():
    # Optional. The saved Gaussian proposal can be used directly.
    from sklearn.mixture import GaussianMixture
    from threadpoolctl import threadpool_limits
    groups=[('base',[651,652,653,654],None,.255,24),('wide',[781,782,783],None,.205,16),
            ('joint',[812,814],None,.16,24),('widejoint',[891,892,893],None,.16,20),
            ('joint',[811],None,.10,14),('joint',[813],None,.08,10)]
    masses=[np.array([.04])]
    means=[np.zeros((1,DIM))]
    covs=[np.eye(DIM)[None,:,:]]
    group=[np.array([0])]
    for j,(label,blocks,fam,share,n) in enumerate(groups,1):
        parts=[]
        for block in blocks:
            path=RES/f'smc_{label}_{block}.npz'
            if block==811:
                # Freeze the pilot even if this SMC run is still advancing.
                snap=DATA/'binary_pilot_811.npz'
                if not snap.exists():
                    with np.load(path) as a:
                        np.savez_compressed(snap,x=a['x'],parent=a['parent'],beta=a['beta'])
                path=snap
            with np.load(path) as a:
                keep=a['parent']==fam if fam is not None else slice(None)
                u=a['x'][keep,:DIM]
                if not label.startswith('wide'):
                    z=wide_unit(u)
                    assert np.allclose(physical(z,True),physical(u))
                    u=z
                parts.append(u)
        x=ndtri(np.clip(np.vstack(parts),1.e-10,1.-1.e-10))
        with threadpool_limits(limits=1):
            fit=GaussianMixture(n_components=n,reg_covar=.000005,max_iter=150,
                random_state=64323+j,init_params='kmeans').fit(x)
        print(label,blocks,n,fit.converged_,fit.n_iter_,flush=True)
        # Regular and diffuse components cover both narrow solutions and tails.
        for factor,prob in [(1.1,.8),(2.9,.2)]:
            masses.append(fit.weights_*share*prob)
            means.append(fit.means_)
            covs.append(fit.covariances_*factor)
            group.append(np.full(n,j))
    w=np.concatenate(masses)
    assert np.isclose(w.sum(),1.)
    np.savez_compressed(PFILE,weights=w/w.sum(),mu=np.concatenate(means),cov=np.concatenate(covs),
           group=np.concatenate(group))
def draw(power,seed):
    with np.load(PFILE) as a:
        z,offset=proposal_draw([a[k] for k in ['weights','mu','cov']],power,seed)
    assert np.exp(offset).max()<=25.00001
    return ndtr(z),offset

def tensor(nd,h):
    # Quadratic form in the four per-band responses, exact for any fixed trajectory.
    nb=4
    q=np.zeros((len(h),nb,nb))
    z=np.zeros((len(h),nb))
    k=np.zeros_like(z)
    bands=[np.flatnonzero(nd.bi[:-1]==b) for b in range(nb)]
    for a,i in enumerate(bands):
        x=h[:,i]
        z[:,a]=x@nd.az[i]
        k[:,a]=x@nd.k[i]
        for b,j in enumerate(bands[:a+1]):
            q[:,a,b]=q[:,b,a]=np.einsum('ij,ij->i',x@nd.Q[np.ix_(i,j)],h[:,j])
    k[:,-1]+=h[:,-1]*nd.k[-1]
    return q.reshape(len(h),16),z,k
def color_parameters(nd,curves,n=32):
    # Integrate the truncated normal in physical slope, avoiding endpoint singularities.
    u,w=quadrature(n)
    a=u*3-2.
    w=w*3*np.exp(-.5*((a+.2)/.5)**2)/(.5*np.sqrt(2*np.pi)*(ndtr(2.4)-ndtr(-3.6)))
    assert abs(w.sum()-1)<1e-9
    sed=spectrum(a)
    Q,Z,K=tensor(nd,curves)
    return Q@(sed[:,:,None]*sed[:,None,:]).reshape(n,-1).T,Z@sed.T,K@sed.T,np.log(w)
def likelihood(nd,curves,n=32,detail=False):
    ev=nd.ev
    q,z,k,w=color_parameters(nd,curves,n)
    a,m,s=integrate(q,z,1.1)
    b,mj,sj=integrate(q+k*k,z+k*ev.Y,1.1)
    log0=-.5*ev.Y**2-np.log(np.sqrt(2*np.pi)*ev.sd*U)
    tr=logsumexp(a+w,axis=1)
    jt=logsumexp(b+w,axis=1)+log0
    if detail:return tr,jt,(m,s,k,softmax(a+w,axis=1),mj,sj,softmax(b+w,axis=1))
    return tr,jt

def inclusion(logt,logj,x,size):
    # Each point has positive inclusion probability. Selection is determined
    # using an approximate curve only. All included points are recomputed.
    assert 0<size<len(x)
    inside=allowed(x)
    p=np.full(len(x),.12/len(x))
    for logw in [logt,logj]:
        w=.5*(softmax(logw)+softmax(np.where(inside,logw,-np.inf)))
        p+=.30*w+.14*np.sqrt(w)/np.sqrt(w).sum()
    scale=brentq(lambda c:np.minimum(1.,c*p).sum()-size,0.,1./p.min())
    return np.minimum(1.,scale*p)
def sample(seed,power=13,size=640):
    ev=Event()
    nd=Nodes(ev,1)
    ref=Nodes(ev)
    x,o=draw(power,seed)
    start=time.perf_counter()
    path=ROOT/'tmp'/f'importance_{seed}'
    path.mkdir(exist_ok=True)
    coarse=[]
    solver=Binary(ev,1,.002,True)
    for j in range(0,len(x),256):
        u=x[j:j+256]
        target=path/f'pilot_{j}.npz'
        if target.exists():
            with np.load(target) as b:
                assert np.allclose(b['x'],u,atol=1.e-13,rtol=1.e-12)
                v=b['ll']
        else:
            y=solver.values(u)
            v=np.array(likelihood(nd,y))
            tmp=target.with_suffix('.cache.npz')
            np.savez_compressed(tmp,x=u,ll=v)
            tmp.replace(target)
        coarse.append(v)
        if j%1024==0:print(seed,'pilot',j,'seconds',round(time.perf_counter()-start,1),flush=True)
    assert solver.invalid==0
    tr,jt=np.concatenate(coarse,axis=1)
    prob=inclusion(tr+o,jt+o,x,size)
    rand=np.random.default_rng(seed+645903)
    chosen=np.flatnonzero(rand.random(len(x))<prob)
    print(seed,'coarse scores',logsumexp(jt+o)-logsumexp(tr+o),
               'ESS',ess(softmax(tr+o)),ess(softmax(jt+o)),'n fine',len(chosen),flush=True)
    fine(seed, x, o, tr, jt, prob, chosen)


def restore(seed):
    """Rebuild exact-epoch curves using the archived inclusion decisions."""
    with np.load(DATA/'particles'/f'importance_{seed}.npz',allow_pickle=False) as data:
        assert int(data['seed']) == seed
        x, offset, tr, jt, prob, chosen = (data[name] for name in
            ('x','offset','coarse_t','coarse_j','pi','chosen'))
        np.testing.assert_array_equal(data['grid'], gap_grid(Event()))
    np.testing.assert_allclose(inclusion(tr+offset, jt+offset, x, 640), prob, atol=1e-10)
    rand = np.random.default_rng(seed+645903)
    np.testing.assert_array_equal(np.flatnonzero(rand.random(len(x)) < prob), chosen)
    fine(seed, x, offset, tr, jt, prob, chosen)


def fine(seed, x, o, tr, jt, prob, chosen):
    start = time.perf_counter()
    ev = Event()
    ref = Nodes(ev)
    path = ROOT/'tmp'/f'importance_{seed}'
    path.mkdir(exist_ok=True, parents=True)
    grid=gap_grid(ev)
    times=np.r_[ref.t,grid]
    def evaluate(draws):
        params=physical(draws,True)
        values=mag(params,times,.00015)
        bad=(values.min(axis=1)<.999)|(~np.isfinite(values).all(axis=1))
        if bad.any():values[bad]=mag(params[bad],times,.000005)
        assert values.min()>.999 and np.isfinite(values).all()
        return values

    # The native solver carries numerical state between trajectories. In the
    # full calculation the pilot precedes the first fine draw. Replay its tail
    # even when restoring from saved scores. These warm-up values never enter
    # the selection, weights or likelihood. Do not reuse cold-start caches.
    parts=[]
    ready=False
    for j in range(0,len(chosen),64):
        u=x[chosen[j:j+64]]
        target=path/f'fine_warm16_{j}.npz'
        if target.exists():
            with np.load(target) as b:
                assert np.allclose(b['x'],u,atol=1.e-13,rtol=1.e-12)
                v=b['curve']
            ready=False
        else:
            if not ready:
                if j==0:
                    Binary(ev,1,.002,True).values(x[-16:])
                else:
                    # Recover the preceding solver state after a cached block.
                    evaluate(x[chosen[j-16:j]])
                ready=True
            v=evaluate(u)
            tmp=target.with_suffix('.cache.npz')
            np.savez_compressed(tmp,x=u,curve=v)
            tmp.replace(target)
        parts.append(v)
        print(seed,'fine',j,len(chosen),'seconds',round(time.perf_counter()-start,1),flush=True)
    v=np.vstack(parts)-1.
    dest=RES/f'importance_{seed}.npz'
    tmp=ROOT/'tmp'/dest.name
    np.savez_compressed(tmp,x=x,offset=o,coarse_t=tr,coarse_j=jt,pi=prob,chosen=chosen,
             baseline=ref.collapse(v[:,:len(ref.t)]),gap=v[:,len(ref.t):],grid=grid,seed=seed)
    tmp.replace(dest)
    print(seed,'finished',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fit',action='store_true')
    p.add_argument('--restore',action='store_true',
                   help='Evaluate the saved draws at the exposure times, skipping the coarse search.')
    p.add_argument('--power',type=int,default=13)
    p.add_argument('--fine',type=int,default=640)
    p.add_argument('seeds',type=int,nargs='*')
    args=p.parse_args()
    if args.fit:mixture()
    for seed in args.seeds:
        if args.restore:
            restore(seed)
        else:
            sample(seed,args.power,args.fine)
