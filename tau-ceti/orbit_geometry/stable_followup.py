"""Scan and deletion stress tests on all eight historical RV controls.

Exploratory, after seeing the stable_stars.tsv results.  When deleting one time
group repeat the full leave-group-out prediction on all the remaining groups.
Keep the original group boundaries and the independently fitted calibration.
"""
from offset_training import *
from target_checks import harmonics
import positive as po

H=eg.R/'historical'

def epochs(s,vel):
    f=H/(s.sid+'.csv')
    assert st.digest(f)==st.meta('metadata',UP/'training/inputs')['epoch_sha256'][s.sid]
    data=st.Epochs(f,s.sid,plx=s.st.parallax,rv=vel)
    eg.check(data.h,s.X,1.e-11)
    assert np.array_equal(s.g,data.groups) and np.array_equal(s.a.transit_id.values,data.ids)
    groups=np.unique(s.g)
    def reduce(mask):
        y=data.reduce(mask)[-1]
        return 1.e3*np.column_stack([y[k] for k in st.METHODS])
    eg.check(reduce(None),s.y,1.e-6)
    folds={}
    for k,g in enumerate(groups):
        y=reduce(s.g!=g)
        eg.check(y,s.fold[k],1.e-6)
        folds[0,g]=y
        for h in groups[:k]:
            folds[g,h]=folds[h,g]=reduce((s.g!=g)&(s.g!=h))
    return folds

def predict(s,X,folds,B,omit=0):
    mask=s.g!=omit
    out=np.zeros_like(s.y)
    for g in np.unique(s.g[mask]):
        test=s.g==g
        train=mask&~test
        y=folds[omit,g]-B
        b,_,rank,_=np.linalg.lstsq(X[train],y[train],rcond=None)
        assert rank==X.shape[1]
        out[test]=y[test]-X[test]@b
    return np.sqrt(np.mean(out[mask]**2,axis=0))

def main():
    lock()
    p=st.original()
    targets=eg.read('stable_stars')
    velocities=pd.read_csv(H/'scales.tsv',sep='\t',dtype={'source_id':str},float_precision='round_trip').set_index('source_id').radial_velocity.fillna(0)
    hist=st.table('lick',UP/'training/inputs').set_index('hip_id')
    assert set(velocities.index)==set(targets.source_id) and len(velocities)==8
    summary=[]; detail=[]
    for ref in targets.query("method=='median'").itertuples():
        j,=np.flatnonzero(p.s.source_id.values==ref.source_id)
        s=p.stars[j]
        folds=epochs(s,velocities.loc[ref.source_id])
        idx=p.train[p.train!=j]
        B=np.column_stack([s.corr(st.fit(p,m,'visits',idx,excluded=[j])) for m in (0,1)])
        A=eg.wave(s.a,eg.DAYS)[0]
        K=harmonics(s)
        X=s.X
        c=np.ones(len(X))
        for label,U in [('base',X),('freeAL',np.c_[X,c]),('K35',np.c_[X,K]),('K35_freeAL',np.c_[X,K,c])]:
            V=np.c_[U,A]
            r0,r1=[predict(s,F,folds,B) for F in (U,V)]
            scale=np.linalg.lstsq(V,s.y-B,rcond=None)[0][-4:].T.reshape(2,2,2)
            sv=np.linalg.svd(scale,compute_uv=False)
            vel=np.sqrt(np.maximum(0.,sv[:,0]**2-sv[:,1]**2))*2*np.pi*eg.AU/(eg.DAYS*86400.*1.e3*s.st.parallax)
            # Maximum overlap with parallax after removing all other nuisance terms.
            W=np.delete(U,4,axis=1)
            f=st.residual(W,U[:,4])
            Z=np.linalg.qr(st.residual(W,A))[0]
            eta=np.sum((Z.T@f)**2)/(f@f)
            jack=[]
            for g in np.unique(s.g):
                a,b=[predict(s,F,folds,B,g) for F in (U,V)]
                jack.append(a-b)
                for m,key in enumerate(st.METHODS):
                    detail.append(dict(hip_id=s.hip,method=key,design=label,drop=g,n_drop=sum(s.g==g),
                                  no_orbit=a[m],orbit=b[m],gain=a[m]-b[m]))
            jack=np.stack(jack)
            for m,key in enumerate(st.METHODS):
                y=s.y[:,m]-B[:,m]
                eg.check([r0[m],r1[m]],[eg.rms(po.held(s,m,y,F)) for F in (U,V)])
                if label=='base':
                    x=targets[(targets.method==key)&(targets.source_id==s.sid)].iloc[0]
                    eg.check([r0[m],r1[m]],[x.fixed_no,x.fixed_with])
                summary.append(dict(hip_id=s.hip,source_id=s.sid,method=key,design=label,
                       groups=len(jack),no_orbit=r0[m],orbit=r1[m],gain=r0[m]-r1[m],
                       positive_drops=sum(jack[:,m]>0),min_gain=jack[:,m].min(),max_gain=jack[:,m].max(),
                       max_parallax_loss=eta,axis_uas=sv[m,0],minor_uas=sv[m,1],K_dark_mps=vel[m],
                       n_historical=hist.loc[s.hip,'N_RV'],historical_rms_mps=hist.loc[s.hip,'rms_mps']))
        print('Recalculated',s.hip,len(folds),'unique ordered training folds',flush=True)
    eg.save('stable_scan',summary);eg.save('stable_deletions',detail)
    t=pd.DataFrame(summary)
    print(t[t.hip_id==112724].drop(columns=['source_id']).round(2).to_string(index=False))
    print(t.assign(positive=t.gain>0).groupby(['method','design']).positive.sum())
if __name__=='__main__':main()
