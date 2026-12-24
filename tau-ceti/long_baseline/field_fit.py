"""Estimate large-scale proper-motion residuals with a bright-star comparison field."""
import argparse
import numpy as np
import pandas as pd
from catalog import OUT, Z, C, save
from motion import rotation, constant_accel, stats

def matrix(d):
    z=d[Z[:4]].to_numpy()
    q=d[C[:10]].to_numpy()
    c=np.zeros((len(d),4,4))
    i,j=np.tril_indices(4)
    c[:,i,j]=q
    c[:,j,i]=q
    return z,c

def huber(x,y):
    """One robust weight for both components of each star. No target data."""
    rhs=x.transpose(0,2,1)@y[...,None]
    a=x.transpose(0,2,1)@x
    b=np.zeros(3)
    for it in range(150):
        r=np.linalg.norm(y-x@b,axis=1)
        s=np.median(r)/np.sqrt(2*np.log(2))
        w=np.minimum(1.,1.5*s/np.maximum(1.e-12,r))[:,None,None]
        new=np.linalg.solve((w*a).sum(0),(w*rhs).sum(0)).ravel()
        if np.max(abs(new-b))<1.e-9: return new
        b=new
    raise RuntimeError('Fit did not converge')

def size(x):
    return np.linalg.norm(x,axis=-1)

def analyze(out=OUT):
    d=pd.read_csv(out/'comparison_stars.tsv',sep='\t',dtype={'source_id':str})
    a=d[d.status=='ok'].copy().reset_index(drop=True)
    sample=(a.subset=='field').to_numpy()
    check=(a.subset=='matched').to_numpy()
    quality=(a.f2.le(3)&a.ruwe.le(1.4)&a.sn.eq(5)).to_numpy()
    use=sample&quality
    assert 8102 not in a.hip.to_list() and not (check&sample).any()
    models=[('preferred',use),('all',sample),('brighter',use&a.G.lt(4.).to_numpy())]
    A=np.array([rotation(x) for x in a[['ra','dec']].to_numpy()])
    sol=pd.read_csv(out/'solutions.tsv',sep='\t').set_index('label')
    target_A=rotation(sol.loc['DR4',['ra','dec']].values)
    targets=pd.read_csv(out/'residual_cov.tsv',sep='\t').query("release=='DR4'")
    target=targets[targets.scenario=='Hip2']
    t,cv=matrix(target)
    t,cv=t[0],cv[0]
    y,c=matrix(a)
    target_legacy=matrix(targets[targets.scenario=='legacy_no_floor'])[0][0]
    feats=a[['legacy_'+k for k in Z[:4]]].to_numpy()
    residuals=a[['hip','source_id','subset','G','ruwe','f2','sn']].copy()
    residuals['quality']=quality
    rot,score,fields,acc=[],[],[],[]
    for case,train in models:
        if train.sum()<20: raise ValueError('Too few controls')
        x=t.copy()
        V=cv.copy()
        for idx,label in [(0,'Hip'),(2,'Gaia')]:
            sl=slice(idx,idx+2)
            a_cov=c[:,sl,sl]
            v=y[:,sl]
            Ch=np.linalg.inv(np.linalg.cholesky(a_cov))
            T=np.linalg.inv(np.linalg.cholesky(cv[sl,sl]))
            def fit(i):
                return huber((Ch@A)[i],(Ch@v[...,None])[i,:,0])
            b=fit(train)
            shift=target_A@b
            det=v-A@b
            dist=size((Ch@det[...,None])[...,0])
            scale=np.median(dist[train])/np.sqrt(2*np.log(2))
            x[sl]-=shift
            # Uniform scatter scale per endpoint is descriptive. Includes real binaries.
            V[sl,:]*=max(1.,scale)
            V[:,sl]*=max(1.,scale)
            if case=='preferred':
                rng=np.random.default_rng(8102)
                ids=np.flatnonzero(train)
                boot=np.array([fit(rng.choice(ids,len(ids))) for _ in range(500)])
                cov_b=np.cov(boot.T)
                V[sl,sl]+=target_A@cov_b@target_A.T
                q=boot@target_A.T
                lo,hi=np.quantile(q,[.025,.975],axis=0)
                residuals[label+'_norm']=dist
                residuals[label+'_east']=det[:,0]
                residuals[label+'_north']=det[:,1]
                for j in range(3):
                    for k in range(3): fields.append(dict(endpoint=label,j=j,k=k,cov=cov_b[j,k]))
            else:
                lo,hi=[np.full(2,np.nan)]*2
            rot.append(dict(case=case,endpoint=label,n=int(train.sum()),rx=b[0],ry=b[1],rz=b[2],
                         field_e=shift[0],field_n=shift[1],east_lo=lo[0],east_hi=hi[0],
                         north_lo=lo[1],north_hi=hi[1],scale=scale))
            variants=[('field_fit',det,x[sl])]
            if case=='preferred':
                variants.extend([('as_published',v,t[sl]),('legacy',feats[:,sl],target_legacy[sl])])
            for method,vals,test in variants:
                dq=size((Ch@vals[...,None])[...,0])
                tq=size(T@test)
                for name,select in [('training',train),('matched',check),('matched_quality',check&quality)]:
                    score.append(dict(case=case,endpoint=label,correction=method,subset=name,n=int(select.sum()),
                                      median_masyr=np.median(size(vals[select])),
                                      median_norm=np.median(dq[select]),target_e=test[0],target_n=test[1],
                                      target_norm=tq,target_amp=size(test),as_large=int(sum(dq[select]>=tq)),
                                      as_large_amp=int(sum(size(vals[select])>=size(test)))))
        ac=constant_accel(x,V,26.25)
        acc.append(dict(case=case,**dict(zip(Z[:4],x)),**dict(zip(C[:10],V[np.tril_indices(4)])),
                        **ac))
    for key,records in [('frame',rot),('frame_scores',score),('frame_acceleration',acc),
                        ('frame_cov',fields),('frame_residuals',residuals)]:
        save(out,key,records)
    print(pd.DataFrame(rot).round(4).to_string(index=False))
    print(pd.DataFrame(score).query('case=="preferred" & subset!="training"').round(4).to_string(index=False))
    print(pd.DataFrame(acc)[['case','east','north','sigma_e','sigma_n','p','unexplained_p']])

if __name__=='__main__':
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=OUT)
    analyze(p.parse_args().out)
