"""Test shifts of Gaia spectra with empirical noise and injections.

Scores are conditional on the calibration and the mean-pattern
projection in blend_test. The same sign is applied to every pixel of
a visit. Pool adjacent visits into larger groups before multiplying.
This is a specificity and power check for the astrometrically predicted
motion. It is not an unrestricted period search or an occurrence test.
"""
from blend_test import *
def resample(t,n,seed,kind):
    rng=np.random.default_rng(seed)
    if kind=='visit':return rng.choice([-1.,1.],(len(t),n)),len(t)
    block=(t-t.min())/float(kind)
    k=np.floor(block[:,None]+rng.random(n))
    label=np.cumsum(np.vstack([np.zeros((1,n),int),np.diff(k,axis=0)!=0]),axis=0)
    u=rng.choice([-1.,1.],(label.max()+1,n))
    return u[label,np.arange(n)],np.median(label[-1])+1
def statistic(a,b):
    L=margin(a,b)
    g=collapse(L)
    best=np.max(L,axis=(0,1,2))
    z=logavg(np.stack([g[p]for p in ('geometry','reverse','physical','wrong')]))
    # The bound applies only to this four-way search for scan effects.
    wide=np.stack([g[c]for c in ('motion','geometry','reverse','physical','wrong')])
    g.update(signed=g['physical']-g['reverse'],increment=g['physical']-g['geometry'],
        rotation=g['physical']-g['wrong'],both=z,largest=wide.max(0),best=best)
    return g
def run_null(tag,source,key,mask,method,vis,idx,blocks,n):
    num=configs(key)[idx]
    name=f'{key}_{mask}_{method}_{vis}_{num}'
    path=F/source
    with np.load(path/f'profile_{name}.npz')as a:
        t=a['t'];f=a['f'];v=a['v'];d=a['d'];b=a['norm'];H=a['inject'];hat=a['hat'];G=a['gram']
    seed=zlib.crc32(('rv_neutral_33_'+blocks+'_'+key+'_'+vis).encode())
    sign,ngroup=resample(t,n,seed,blocks)
    assert max(hat)<.98 and len(t)==d.shape[-1]
    truth=statistic(d.sum(-1),b)
    r=rd(path/f'delta_{name}.csv')
    assert max(abs(truth[m['model']]-float(m['log']))for m in r)<1.e-6
    z=d.reshape(-1,len(t))
    # Adjustment for leverage of the time-invariant spectrum (and
    # optional nuisance terms). These are wild-bootstrap calibrations,
    # not exact permutation probabilities for uneven noise.
    z=z/np.sqrt(1.-hat)
    seeds=[0,3,5,6]if key=='w33'else [0,3,5,4]
    store={j:defaultdict(list)for j in seeds}
    for first in range(0,n,96):
        col=sign[:,first:first+96]
        q=(z@col).reshape(d.shape[:-1]+(col.shape[1],))
        for j in seeds:
            score=statistic(q+H[...,j,None],b[...,None])
            for k,u in score.items():store[j][k].extend(u)
    label=dict(tag=tag,source=source,key=key,mask=mask,method=method,vis=vis,num=num,
        pair=r[0]['pair'],block=blocks,seed=seed,epochs=len(t),ngroup=ngroup,n=n,leverage=hat.max())
    rows=[];bank={}
    for j,g in store.items():
        for k,q in g.items():
            if k=='null':continue
            a=truth[k];u=np.asarray(q)
            v=np.asarray(store[0][k]);lower,upper=np.percentile(v,[95.,99.])
            bank[MODELS[j][0]+'_'+k]=u.astype('f4')
            bigger=int((u>=a).sum())
            rec=dict(**label,insert=MODELS[j][0],snr=np.sqrt(G[j,j]),score=k,value=a,ge=bigger,p=(bigger+1.)/(n+1.),
                mean=np.mean(u),median=np.median(u),sd=np.std(u),q05=np.percentile(u,5.),q95=np.percentile(u,95.),q99=np.percentile(u,99.),
                t05=lower,t01=upper,rate05=np.mean(u>=lower),rate01=np.mean(u>=upper),positive=np.mean(u>0.),strong=np.mean(u>np.log(10.)))
            rows.append(rec)
    dest=F/tag;dest.mkdir(exist_ok=True)
    save(dest/f'power_{blocks}_{name}.csv',rows)
    np.savez_compressed(dest/f'raw_{blocks}_{name}.npz',**bank)
    print(label,[round(r['p'],4)for r in rows if r['insert']=='null'],flush=True)
if __name__=='__main__':
    tag,src,keys,masks,methods,vis,ids,blocks,n=sys.argv[1:10]
    cases=list(product(keys.split(','),masks.split(','),methods.split(','),vis.split(','),map(int,ids.split(',')),blocks.split(',')))
    run_null(tag,src,*cases[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(n))
