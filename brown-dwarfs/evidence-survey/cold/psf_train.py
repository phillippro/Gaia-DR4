"""Cross-fit the empirical detector response at the *source* level.
Use the other stars only. The held-out objects are never included
in a later calibration step. Summary widths are screening diagnostics.
"""
from psf_model import *
from itertools import product
def summarize(T,lab):
    m,e=T.residual()
    out=[];quality=[]
    Z=T.Z;ids=T.ids
    for j in sorted(set(T.group)):
        mask=T.group==j;ok=T.ok&mask
        r=dict(**lab,star=j,nccds=mask.sum(),nvisits=len(np.unique(ids[mask])),kept=ok.sum(),
              median_snr=np.median(T.snr[mask]),median_score=np.median(T.std[mask]),
              q90=np.quantile(T.std[mask],.90),motion=np.median(abs(T.dc[mask])))
        sels=sorted(set(ids[ok]))
        r['clean']=sum(np.sum((ids==i)&ok)>=4 for i in sels)
        quality.append(r)
        for i in sels:
            q=np.flatnonzero((ids==i)&ok)
            if len(q)<3:continue
            rr=dict(**lab,star=j,id=int(i),n=len(q),fov=int(Z[q[0],1]),row=int(Z[q[0],2]),time=np.mean(Z[q,4])/Y-7.5,
                 angle=np.degrees(np.angle(np.mean(np.exp(1j*np.radians(Z[q,5]))))),scale=np.mean(Z[q,7]),
                 snr=np.median(T.snr[q]),fit=np.median(T.std[q]),phase=np.mean(np.cos(2.*np.pi*T.loc[q])))
            for name,b in [('all',q),('low',q[Z[q,3]<6]),('high',q[Z[q,3]>=6])]:
                if len(b)<2:
                    for k in ('value','error','med','scatter'):rr[name+'_'+k]=''
                    continue
                x=m[b];s=np.maximum(e[b],1.e-5);cen=np.median(x)
                scale=max(np.median(s),1.4826*np.median(abs(x-cen)))
                w=1./((s*s+.25*scale**2)*(1.+((x-cen)/(2.8*scale))**2))
                rr[name+'_value']=np.average(x,weights=w)
                rr[name+'_error']=max(1./np.sqrt(sum(w)),scale/np.sqrt(len(b)))
                rr[name+'_med']=cen;rr[name+'_scatter']=scale
            out.append(rr)
    return quality,out
def train(tag,code,method,fold,steps,thin=False):
    src=controls(code,'quiet'if tag=='epQuiet'else 'kernel')
    Z,ids,y=src
    n=16 if tag=='epQuiet' and code=='A34' else cats(code)
    assert set(Z[:,0])==set(range(n))
    ix=np.ones(len(Z),bool)if fold<0 else Z[:,0].astype(int)%4!=fold
    if thin:ix&=(np.arange(len(ix))%9==0)
    raw=src if fold<0 else [v[~ix]for v in src]
    train=Training(*[v[ix]for v in src],code,method)
    hist=train.train(steps)
    e,d,d2=check(train)
    P=WIN/tag;P.mkdir(exist_ok=True)
    stem=f'{code}_{method}_{fold}'
    np.savez_compressed(P/f'cal_{stem}.npz',**{'c'+str(i):x for i,x in enumerate(train.coeff)})
    lab=dict(tag=tag,code=code,method=method,fold=fold)
    his=[dict(**lab,**h,spline_error=e,gradient_error=d,curve_error=d2)for h in hist]
    save(P/f'history_{stem}.csv',his)
    # For the reference fit, evaluate the science target. Other
    # folds estimate the held-out error for an unrelated field source.
    t=Training(*(science(code)if fold<0 else raw),code,method)
    t.set(train.coeff);t.fit(10)
    if fold>=0:assert not set(t.group)&set(train.group)
    qc,r=summarize(t,lab)
    for row in qc:print('held out',row['star'],row['clean'],row['median_score'],flush=True)
    save(P/f'qc_{stem}.csv',qc);save(P/f'moment_{stem}.csv',r)
def load(tag,code,method,fold=-1,key=None):
    sample=science(code,key)if fold<0 else controls(code,'quiet'if tag=='epQuiet'else 'kernel')
    if fold>=0:
        m=sample[0][:,0].astype(int)%4==fold
        sample=[x[m]for x in sample]
    t=Training(*sample,code,method)
    with np.load(WIN/tag/f'cal_{code}_{method}_{fold}.npz')as u:
        t.set([u['c'+str(i)]for i in range(len(t.coeff))])
    t.fit(10)
    return t
if __name__=='__main__':
    tag,codes,methods,folds,steps=sys.argv[1:6]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    a=list(product(codes.split(','),methods.split(','),map(int,folds.split(','))))
    train(tag,*a[i],int(steps),'--thin'in sys.argv)

