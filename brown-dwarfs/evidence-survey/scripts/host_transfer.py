"""Signal transfer between A and B with a normalized matched-amplitude prior.
Repeat with contamination, with and without the uncertain annual offset scale.
A period-conditioned path uses the same period restriction for both endpoints.
"""
from links import *
from hierarchy import setup1
def settings():
    return [('robust02','base',False),('scale02','base',True),
            ('scale05','fixed277',True),('scale06','segment_470_540',True)]
def calculate(i,n=4096,moves=24):
    which,rep=divmod(i,6)
    folder,preset,season=settings()[which]
    k='206893'
    m=Model(k,data=setup1(k,'usual') if season else config(k))
    order=list(permutations([1,2,4]))[rep]
    a=[3,2,1,3,0,2][rep];order=order[:a]+(8,)+order[a:]
    start=time.time();seed=500880+i
    rng=np.random.default_rng(seed)
    results=list(list_results(k,2,[folder]))
    assert len(results)>=2
    path,info=results[rep%min(len(results),2)]
    assert info['preset']==preset
    with np.load(path) as z:
        w=probability(z['lw']);X=z['x'];q=prior(X,m.nw,'B')
        ii=resamp(w*q,n,rng)
        g=Common(m,z['chart'],info['scale'])
        g.post=Posterior(m,'B',scale=info['scale'],chart=z['chart'],preset=preset)
        U=z['u'][ii];err,dl=validate(m,X[ii[:60]])
        Lq,_=g.evaluate(U,0,0)
        check,x=g.post.batch(U,True)
        np.testing.assert_allclose(x,X[ii],rtol=1.e-9,atol=1.e-6)
        np.testing.assert_allclose(Lq,check+np.log(q[ii]),rtol=1.e-9,atol=1.e-6)
    Z=ndtri(U);a=0;gain=0.;rows=[]
    for h in order:
        Z,v,steps,survive=transit(g,Z,a,a+h,moves,rng)
        gain+=v
        md=dict(hd=k,folder=folder,preset=preset,annual=int(season),rep=rep,source=info['seed'],seed=seed,start=a,end=a+h,channel=h,
                n=n,moves=moves,steps=steps,increment=v,lnZrel=gain,ancestors=survive,max_error=err,logL_error=dl,elapsed=time.time()-start,
                Bprior_adjust=np.log(w@q),Bprior_ess=ess(w*q),Bmatched_logz=info['logz']+np.log(w@q))
        print(i,a,h,v,gain,survive,round(md['elapsed'],2),flush=True)
        rows.append(md);a+=h
    write('transferred_%02d'%i,rows)
if __name__=='__main__':calculate(*map(int,sys.argv[1:]))

