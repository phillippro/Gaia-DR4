"""Bayes factors for log-uniform rectangles inside the broad satellite prior.

Use the posterior of the smaller model (wide or wide+A) and the posterior of
the larger model restricted to that rectangle. On the common latent cube the
seven additional uniforms cancel in a Bennett ratio. The smaller posterior
is independent of them. In well-sampled cells this avoids dividing two noisy
nested evidences. Sparse reverse samples are explicitly marked. Validate the
weighted integral and the mass & period coordinate transforms.
"""
from ratio import *
from scipy.stats import qmc
from scipy.special import logsumexp
from pathlib import Path
PER=[10.,30.,100.,300.,1000.]
F=[.001,.003,.01,.03,.1]
def choices():
    lines=[(k,'default') for k in IDS+['13724','176535','112863','206505','33632','19467','174429','4113']]
    lines.extend([('206893','season'),('206893','order6'),('190406','season'),('72946','season'),
                  ('206893','new'),('206893','newseason')])
    return lines
def engine(k,case):
    if case in ('season','order6','newseason'):return 'flex'
    if k in ('33632','19467','174429','4113'):return 'more'
    return 'normal'
def configure(k,case,j,rep):
    assert os.environ.get('BD_LINKS')==engine(k,case)
    params=config(k);name=None;ix=rep;cls=Posterior
    if case in ('season','order6'):
        from hierarchy import setup1,specs
        tag='order6' if case=='order6' else 'usual'
        params=setup1(k,tag);i=specs().index((k,j,'base',tag,0.))
        name='scale%02d'%i
    elif case in ('new','newseason'):
        from replaced import replace,directory
        params=replace(k)
        name=directory(k,'bracket',j)
    elif k=='4113':
        from known4113 import Planet
        cls=Planet;name='planet4113'
    elif k in ('33632','19467','174429'):name='added'
    elif k in ('176535','112863','206505'):name='shortarc'
    elif k=='13724':name='supplement'
    elif k in IDS:name=['main','slice','third'][rep];ix=0
    else:raise ValueError((k,case))
    path,info=list(list_results(k,j,[name]))[ix]
    m=Model(k,data=params)
    with np.load(path) as f:
        obj=cls(m,HOSTS[j],info['scale'],chart=f['chart'])
        # Keep samples with their original weights. The reverse conditional
        # density can be broad even when some posterior bins are sparse.
        w=probability(f['lw']);u=f['u'];x=f['x'];meta=f['meta']
        sel=np.argsort(-w)[:16]
        np.testing.assert_allclose(obj.batch(u[sel],True)[1],x[sel],atol=1.e-6,rtol=1.e-8)
    return obj,u,w,x,meta,name,info['seed']
def overlap_ratio(v,d,w):
    # Samples are normalized separately at each endpoint. Effective independent
    # sample size is limited by the underlying weighted posterior draws.
    def loss(t):return expit(v-t).mean()-np.dot(w,expit(t-d))
    return brentq(loss,-180.,180.,xtol=1.e-9)
def work(job,exponent=15):
    task,rep=divmod(job,3);k,case=choices()[task]
    seed=1413091+job
    rng=np.random.default_rng(seed)
    start=time.time()
    report=[];check=[]
    for j in ([1] if k=='4113' else [0,1]):
        p,V,w,X,M,low,sl=configure(k,case,j,rep)
        b,U,a,Y,N,hi,sh=configure(k,case,j+2,rep)
        l=p.n+7*j;n=2**exponent
        ii=resamp(w,n,rng)
        net=qmc.Sobol(7,scramble=True,seed=rng).random_base2(exponent)
        u=insert(V[ii],net,j,p.n)
        t,B=b.batch(u,True);v=t-p.batch(V[ii])
        assert np.allclose(B[np.isfinite(v),l:l+2],np.log([10.,.001])+np.log(100.)*net[np.isfinite(v),:2],atol=5.e-9,rtol=0.)
        # Extremely small posterior weights have zero impact. Keep all finite draws.
        pick=a>1.e-15
        U=U[pick];Y=Y[pick];N=N[pick];a=a[pick]/a[pick].sum()
        reverse=b.batch(U)-p.batch(drop(U,j,p.n))
        assert np.isfinite(v).any() and not np.isnan(reverse).any() and np.min(reverse)>-np.inf
        assert np.allclose(Y[:,l:l+2],np.log([10.,.001])+np.log(100.)*U[:,l:l+2],rtol=0.,atol=5.e-9)
        z=overlap_ratio(v,reverse,a)
        pt,fract=np.exp(Y[:,l:l+2]).T
        assert np.allclose(N[:,9+3*j],N[:,5]*fract)
        ep,ef=([10.,.001]*np.exp(np.log(100.)*net[:,:2])).T
        elem=orbit_values(Y,N,HOSTS[j+2],p.n,j)
        safe=elem['apo']<=elem['limit']
        details=dict(hd=k,case=case,rep=rep,seed=seed,baseline=j,small=low,large=hi,seed0=sl,seed1=sh,N=n,ess0=ess(w),ess1=ess(a),logBF=z)
        total=0.;unc=0.
        def cell(label,lo,up,f,g):
            nonlocal total,unc
            pick=(ep>=lo)&(ep<up)&(ef>=f)&(ef<g)
            use=(pt>=lo)&(pt<up)&(fract>=f)&(fract<g)
            before=np.log(up/lo)*np.log(g/f)/np.log(100.)**2
            pp=a[use].sum()
            da=a[use]/pp if pp>0. else np.empty(0)
            ell=v[pick];rho=reverse[use]
            factor=np.exp(z)*pp/before
            fr=logsumexp(ell)-np.log(len(ell))
            wf=probability(ell) if np.isfinite(fr) else np.zeros(len(ell))
            result=dict(**details,cell=label,lowP=lo,highP=up,lowF=f,highF=g,prior=before,post=pp,
                 n0=pick.sum(),n1=use.sum(),ess_rev=ess(da) if pp>0 else 0.,BF_post=factor,ln_forward=fr,
                 ess_fwd=ess(wf) if wf.any() else 0.)
            if pp>0.:
                try:
                    s=overlap_ratio(ell,rho,da);d=2.*expit(ell-s).mean()
                except ValueError:s=-np.inf;d=0.
                ru=expit(ell-s) if np.isfinite(s) else np.zeros_like(ell)
                rv=expit(s-rho)*da if np.isfinite(s) else np.zeros_like(da)
                ex=ess(ru) if ru.any() else 0.
                ey=ess(rv) if rv.any() else 0.
                valid=int(min(ex,ey)>35. and ess(da)>50. and d>.02)
                result.update(ln_cell=s,overlap=d,min_effective=min(ex,ey),usable=valid,
                   safe=da@safe[use])
                for name,arr in [('m',elem['m']),('f',fract),('K',elem['K']),('alpha',elem['alpha'])]:
                    for suf,value in zip(('50','90','95'),quant(arr[use],da,[.50,.90,.95])):result[name+suf]=value
                if label=='grid':total+=before*np.exp(s);unc+=before*(1.-valid)
            else:
                result.update(usable=0,overlap=0.,min_effective=0.)
                if label=='grid':unc+=before
            report.append(result)
        for lo,up in zip(PER,PER[1:]):
            for f,g in zip(F,F[1:]):cell('grid',lo,up,f,g)
            cell('period',lo,up,.001,.1)
        for f,g in zip(F,F[1:]):cell('fraction',10.,1000.,f,g)
        cell('full',10.,1000.,.001,.1)
        if k=='206893':
            for lo,up in [(263.7105,291.4695),(470.,540.)]:
                cell('window',lo,up,.001,.1)
                for f,g in [(.001,.01),(.01,.03),(.03,.1)]:cell('band',lo,up,f,g)
        grid=[v for v in report if v['baseline']==j and v['cell']=='grid']
        assert abs(sum(v['prior'] for v in grid)-1.)<1.e-8
        assert abs(sum(v['post'] for v in grid)-1.)<1.e-8
        assert np.isclose(total,0.) or np.isfinite(total)
        check.append(dict(**details,ln_integral=np.log(total),delta=np.log(total)-z,unsupported=unc,
              ncell=len(grid),valid=sum(v['usable'] for v in grid),sec=time.time()-start))
        print(check[-1],flush=True)
    write('cells_%03d'%job,report);write('cellscheck_%03d'%job,check)
if __name__=='__main__':work(*map(int,sys.argv[1:]))
