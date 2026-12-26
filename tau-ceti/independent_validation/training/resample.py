"""Hold model identity fixed and refit on whole resampled training stars."""
from calibrate import *

def lock():
    s=json.loads((OUT/'selection.json').read_text())
    assert s['protocol_sha256']==digest(HERE/'Protocol.md')
    assert s['specification']=={k:vars(v) for k,v in SPECS.items()}
    return s

def checkold(p,m,b):
    prev=load('old_test')
    key=METHODS[m]
    q=prev[(prev.method==key)&(prev.calibration=='affine')].set_index('source_id').loc[p.s.source_id[p.test]]
    coef=load('old_model')
    close(b[:3],coef[coef.method==key].value.to_numpy()[:3])
    close(p.H[p.test]@b[:4],q.prediction.to_numpy())
    close(p.score(b,p.test,m),q.corrected.to_numpy())
    close(p.score(b*0.,p.test,m),q.base.to_numpy())
    target=load('old_target')
    r=target[(target.method==key)&(target.period_d==0)].iloc[0]
    close(p.score(b,[p.tau],m),r.corrected)
    close(p.stars[p.tau].corr(b).mean(),r.offset)
    
def sample_cal(p,choice,reps=BOOT):
    # Same training draws as the archived old calibration, paired across fits.
    train_idx=np.random.default_rng(1070031).choice(p.train,size=(reps,len(p.train)))
    test_idx=np.random.default_rng(1070032).integers(len(p.test),size=(reps,len(p.test)))
    assert set(train_idx.ravel()).isdisjoint(p.test)
    out=[]
    coeff=[]
    tau=[]
    keep={}
    names=list(dict.fromkeys(['old',choice,'orbit_visits']))
    for m,method in enumerate(METHODS):
        point={'raw':np.zeros(NTERM)}
        dist={'raw':np.zeros((reps,NTERM))}
        for name in names:
            b=fit(p,m,name,p.train,p.test)
            if name=='old':
                checkold(p,m,b)
            B=np.vstack([fit(p,m,name,ids,p.test) for ids in np.array_split(train_idx,20)])
            print('Resampled',method,name,len(B),flush=True)
            assert np.isfinite(B).all()
            keep[method+'_'+name]=B
            point[name]=b
            dist[name]=B
            if name=='old':
                test=load('old_model')
                test=test[test.method==method].iloc[:3]
                close(interval(B[:,:3]),test[['low','high']].to_numpy().T,2.e-4)
            for k,key in enumerate(HKEYS+ZKEYS):
                lo,hi=interval(B[:,k])
                coeff.append(dict(method=method,name=name,term=key,beta=b[k],lo=lo,hi=hi))
            star=p.stars[p.tau]
            co=star.corr(b)
            samples=star.corr(B)
            l,h=interval(samples.mean(axis=1))
            tau.append(dict(method=method,name=name,b_const=b[:4]@star.H,mean=co.mean(),
                            sd=co.std(ddof=1),minimum=co.min(),maximum=co.max(),lo=l,hi=h))
        for j,kind in enumerate(['five','catalogue']):
            metrics={}
            for name in point:
                q=p.score(point[name],p.test,m,j)
                Q=p.score(dist[name],p.test,m,j)
                metrics[name]=(q,Q)
            for name in names:
                for ref in ('raw','old',choice):
                    if ref==name or (name=='old' and ref!= 'raw'):
                        continue
                    q,Q=metrics[name]
                    a,A=metrics[ref]
                    gain=a-q
                    diff=np.take_along_axis(A-Q,test_idx,axis=1)
                    pr=np.median(diff,axis=1)
                    lo,hi=interval(pr)
                    total=np.median(gain)
                    ratio=100*(1-np.exp(np.mean(np.log(q/a))))
                    lr=np.take_along_axis(np.log(Q/A),test_idx,axis=1)
                    li,ui=interval(100*(1-np.exp(lr.mean(1))))
                    wins=int(sum(gain>0))
                    n=int(sum(gain!=0))
                    signp=min(1.,2.*sum(math.comb(n,k) for k in range(min(wins,n-wins)+1))/2.**n)
                    out.append(dict(method=method,fit=kind,name=name,reference=ref,stars=len(q),
                      base=np.median(a),rms=np.median(q),gain=total,lo=lo,hi=hi,
                      better=wins,worse=n-wins,sign_p=signp,geo_pct=ratio,geo_lo=li,geo_hi=ui,
                      bootstrap=len(test_idx),both_sets=True))
    save('test_intervals',out)
    save('coefficients',coeff)
    save('tau_bias',tau)
    np.savez_compressed(OUT/'draws.npz',**keep)
    print(pd.DataFrame(out).query('fit=="five" and reference=="old"').round(4).to_string(index=False),flush=True)

if __name__=='__main__':
    sample_cal(Pool().stats(),lock()['best'])

