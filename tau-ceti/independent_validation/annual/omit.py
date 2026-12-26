"""Redo the whole brightness calibration on AF2-9 and quantify its effect."""
from analyze import (np,pd,ROWS,TAU,METHODS,load,save,OUT,TRIALS,SEED,
                     P,close,describe,wave,project,rms)
from detector import robust,design,rank_corr,geometry

def response(a,m):
    q=project(a[ROWS].values)
    M=np.eye(len(q))-q@q.T
    z=M@np.column_stack([a[m],np.ones(len(a))])
    Q=project(M@wave(a,P))
    A=Q.transpose(0,2,1)@z
    sc=A.transpose(0,2,1)@A/len(a)
    return sc[:,0,0],-2.*sc[:,0,1],sc[:,1,1],z[:,1]@z[:,0]/(z[:,1]@z[:,1]),rms(z[:,0])

def run():
    train=load('training')
    sample=load('sample')
    after=load('af2_9')
    old=load('fixed',OUT)
    ref=load('bootstrap')
    tr=design(train)
    x=design(sample)
    idx=np.random.default_rng(1070031).integers(len(train),size=(TRIALS,len(train)))
    take=np.random.default_rng(SEED).integers(25,size=(TRIALS,25))
    g={s:a for s,a in after.groupby('source_id')}
    assert set(g)==set(train.source_id)|set(sample.source_id)
    rows=[]
    stars=[]
    for m in METHODS:
        offsets=np.array([geometry(g[sid])[0]@g[sid][m].values for sid in train.source_id])
        b=robust(tr[None],offsets[None])[0]
        draws=np.vstack([robust(tr[h],offsets[h]) for h in np.array_split(idx,20)])
        q=np.quantile(draws,[.025,.975],axis=0)
        orig=ref[[m+'_intercept',m+'_G',m+'_color']].values
        target=draws@x.T
        previous=orig@x.T
        ct=[]
        histories=[]
        for i,s in enumerate(sample.source_id):
            hold=old[(old.source_id==s)&(old.method==m)].set_index('days').loc[list(P)]
            a=g[s]
            p=x[i]@b
            s0,s1,s2,offset,sigma=response(a,m)
            def contrast(d,c0,c1,c2):
                c=d[...,None]
                y=np.sqrt(c0)-np.sqrt(np.maximum(0.,c0+c*(c1+c*c2)))
                return y[...,1]-.5*(y[...,0]+y[...,2])
            hist=contrast(target[:,i],s0,s1,s2)
            prior=contrast(previous[:,i],hold.s0.values,hold.s1.values,hold.s2.values)
            value=contrast(np.array(p),s0,s1,s2)
            d0=hold.raw_rms.values-hold.external_rms.values
            old_value=d0[1]-.5*(d0[0]+d0[2])
            ct.append([value,old_value])
            histories.append([hist,prior])
            stars.append(dict(method=m,source_id=s,split=sample.split.iloc[i],prediction=p,offset=offset,
                projection=-.5*s1[1]/s2[1],raw385=np.sqrt(s0[1]),corrected385=np.sqrt(s0[1]+p*(s1[1]+p*s2[1])),
                contrast=value,old_contrast=old_value,base_rms=sigma))
        current,base=np.array(ct)[:25].T
        new,original=np.array(histories)[:25].T.transpose(1,0,2)
        def bt(z):
            return np.median(np.take_along_axis(z,take,axis=1),axis=1)
        check=load('summary',OUT)
        r=check[(check.method==m)&(check.endpoint=='contrast')&(check.correction=='external')].iloc[0]
        info=describe(base,bt(original))
        close([info[k] for k in ['median','lower','upper']],r[['median','lower','upper']].to_numpy(float))
        pool=pd.DataFrame(stars[-26:-1])
        diff=describe(current-base,bt(new-original))
        row=dict(method=m,b0=b[0],G=b[1],Glo=q[0,1],Ghi=q[1,1],C=b[2],
                 rank=rank_corr(pool.prediction,pool.projection),
                 n_shrunk=int(sum(pool.corrected385<pool.raw385)),
                 **describe(current,bt(new)),paired_diff=diff['median'],diff_lo=diff['lower'],diff_hi=diff['upper'])
        rows.append(row)
        print(row,flush=True)
        print('Tau',stars[-1],flush=True)
    save('omit_summary',rows)
    save('omit_stars',stars)

def normalize():
    near=load('field')
    tests=load('visits')
    rows=[]
    for label,a in [('field',near),('test',tests[tests.source_id!=TAU]),('tau',tests[tests.source_id==TAU])]:
        for sid,star in a.groupby('source_id'):
            for m in METHODS:
                s0,s1,s2,offset,sigma=response(star,m)
                proj=-.5*s1[1]/s2[1]
                along=abs(proj)*np.sqrt(s2[1])
                frac=along/sigma
                assert 0.<=frac<=1.+1.e-7
                rows.append(dict(method=m,cohort=label,source_id=sid,offset=offset,
                               projection=proj,absolute=abs(proj),projected_rms=along,
                               five_rms=sigma,signed_rms_fraction=frac*np.sign(proj),absolute_fraction=frac))
    save('normalized',rows)
    print(pd.DataFrame(rows).groupby(['method','cohort'])[['offset','absolute','five_rms','absolute_fraction']].median())

if __name__=='__main__':
    normalize()
    run()
