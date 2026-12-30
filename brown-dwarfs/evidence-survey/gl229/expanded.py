"""Re-fit the resolved inner binary on an explicitly selected sample and clock.

Tasks 0..3 are two independent runs at each of two RV calibrations. Tasks
4..19 add controls with the same RV alternatives. The posterior is also a
proposal for the outer calculation, which re-evaluates the original data.
"""
from bridge_pair import *
import hashlib
cases=('base','shared','night','night_shared','vary','vary_shared','omit','omit_shared','scale','scale_shared')
def identity(n=10):
    assert SET and CLOCK=='bary'
    with np.load(D/('closures_'+SET+'.npz')) as f:nt=len(f['tm']);ep=len(set(f['epoch']))
    assert 22<=nt<=36 and 5<=ep<=7
    c=read(D/'clock_rv.csv');rows=[]
    rng=np.random.default_rng(316850)
    for kind in cases[:n]:
        p=model(kind);b=p.init.copy()
        assert np.allclose(p.allt[-7:],[float(a['bary']) for a in c],atol=1.e-9,rtol=0.)
        assert p.nt==nt and p.j_end==ep+11
        np.testing.assert_allclose(b,p.transform(cube(p,b)))
        for j in range(3):
            x=b.copy() if not j else p.transform(rng.uniform(size=p.dim))
            z=orbit(x,p.allt)
            fit=observed(p,x,PLX,x[6],None,np.zeros(7))
            l0=p.function(x);l=direct(p,x,fit)
            np.testing.assert_allclose(l,l0,atol=1.e-8,rtol=1.e-12)
            u=Phase('base' if p.shared==0. else 'shared')
            if not j and not kind.startswith(('omit','night')):
                np.testing.assert_allclose(u.function(u.init),l,atol=1.e-8)
            if kind=='base':
                A=p.cparg(x,z[:nt])
                h=np.array([whiten(d,reference_code(d,p.uv[i],A[i,:2],A[i,2]),A[i,3],x[9],not j) for i,d in enumerate(p.rec)])
                np.testing.assert_allclose(p.cp(A,x[9]),h,rtol=1.e-9,atol=1.e-8)
            rows.append(dict(sample=SET,epoch=ep,n=nt,channels=sum(p.ns),dim=p.dim,kind=kind,test=j,lnL=l0,err=l-l0))
    write('compare',rows)
    print('verified',SET,nt,ep,max(abs(r['err']) for r in rows),flush=True)
def nested(i,live=600):
    assert SET and CLOCK=='bary' and 0<=i<20
    kind=cases[(i//4)*2+i%2]
    alg=['rwalk','rslice'][i//2%2]
    p=model(kind)
    seed=1497311+int(hashlib.sha256((SET+CLOCK).encode()).hexdigest()[:6],16)+i
    task=i;tag=kind+'_%02d'%task
    rng=np.random.default_rng(seed)
    t0=time.time()
    print(SET,CLOCK,kind,i,alg,seed,p.dim,p.nt,np.bincount(p.e),flush=True)
    def status(r,n,c,**kw):
        if n and n%2000==0:
            print(tag,n,c,round(r.loglstar,1),round(r.logz,2),round(r.delta_logz,2),round(time.time()-t0,1),flush=True)
    s=dynesty.NestedSampler(p.function,p.transform,p.dim,nlive=live,sample=alg,bound='multi',rstate=rng,walks=48,slices=6)
    s.run_nested(dlogz=.075,print_func=status)
    r=s.results
    info=dict(variant=kind,task=task,live=live,alg=alg,seed=seed,lnZ=r.logz[-1],lnZe=r.logzerr[-1],maxlogl=r.logl.max(),ncall=r.ncall.sum(),time=time.time()-t0,files=p.nt,epochs=len(set(p.e)),channels=sum(p.ns))
    print(info,flush=True)
    store(tag,p,r.samples,r.logwt,r.logl,info)
if __name__=='__main__':
    if sys.argv[1]=='test':identity();initial()
    else:nested(*map(int,sys.argv[1:]))
