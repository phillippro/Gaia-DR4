"""Replay the detector comparison on different stars. No mask choices fitted."""
from external import select, table_of, CACHED
from scans import *
from mask_test import solve, RESPONSE, matrix, vectorized_null
from scipy.stats import spearmanr, rankdata

def extract():
    meta,_=select()
    ids=load('previous_fits').query('status=="ok"').source_id
    assert len(ids)==313 and set(ids).isdisjoint(load('stars').source_id)
    meta=meta.set_index('source_id')
    groups=table_of(CACHED,ids)
    obs=[];start=0
    for sid,(source,d) in enumerate(groups):
        row=meta.loc[source]
        a=Epochs(io.BytesIO(d.to_csv(index=False,lineterminator='\n').encode()),source,
            plx=np.nan_to_num(row.parallax),rv=np.nan_to_num(row.radial_velocity))
        _,r,_,_=a.reduce()
        j,k=np.where(a.mask & (a.gate==4) & a.sat & (np.arange(9)[None,:]>0))
        assert (a.d.g_mag.values==a.d.g_mag.median()).all()
        obs.append(pd.DataFrame(dict(idx=j+start,sid=sid,source_id=source,al=r[j,k]*1.e3,af=k+1,
             peak=a.d.multipeak.values[j],blend=a.d.blended.values[j],ci=array(a.d.source_dist_to_last_ci)[j,k],
             row=a.row[j],fov=a.fov[j],cell=100*a.fov[j].astype(int)+10*a.row[j].astype(int)+k+1,
             g_ipd=a.d.g_mag.values[j],nu=a.d.nu_eff_used_in_astrometry.values[j])))
        start+=len(a.ids)
        if sid%50==49:print(sid+1,'stars',flush=True)
    q=pd.concat(obs,ignore_index=True)
    q=q[q.groupby('idx').af.transform('size')>=5].copy()
    q['r']=q.al-q.groupby('idx').al.transform('mean')
    assert len(q.source_id.unique())==len(ids)
    pack('replication',q)
    return q

def rerank(q,ref,draws=500):
    a=q.groupby(['cell','sid'])[['r','g_ipd','nu']].median().reset_index()
    rng=np.random.default_rng(2008128)
    ss=q.sid.nunique()
    assert ss==q.sid.max()+1
    W=np.r_[np.ones((1,ss)),rng.multinomial(ss,np.ones(ss)/ss,size=draws)]
    res=np.zeros((len(ref),len(W)))
    unstable=np.zeros(len(W))
    for i,key in enumerate(ref.cell):
        d=a[a.cell==key]
        X=matrix(d.g_ipd.values,d.nu.values)
        X=X/(X*X).mean(0)**.5
        xnorm=np.mean((d.g_ipd.values-4.)**4)**.5
        w=W[:,d.sid.values]
        XX=(X[:,:,None]*X[:,None,:]).reshape(len(X),25)
        y=d.r.values
        XY=X*y[:,None]
        def get(v):return np.linalg.solve((v@XX).reshape((-1,5,5)),(v@XY)[:,:,None])[:,:,0]
        coef=get(w)
        for step in range(300):
            z=get(w*np.minimum(1.,150./np.maximum(abs(coef@X.T-y),1.e-10)))
            change=np.max(abs(z-coef),axis=1)
            coef=z
            if np.max(change)<1.e-4:break
        unstable+=change>.1
        res[i]=coef[:,-1]/xnorm
        if i%20==19:print('bootstrap cells',i+1,flush=True)
    for label in (10*ref.fov+ref.row).unique():
        mask=(10*ref.fov+ref.row).values==label
        res[mask]-=res[mask].mean(0)
    print('Resampled stars with at least one unstable cell',np.count_nonzero(unstable[1:]))
    assert not np.any(unstable)
    np.testing.assert_allclose(res[:,0],ref.value,atol=1.e-3)
    save('replication_draws',pd.DataFrame({'draw':np.arange(len(unstable)),'changes_over_0.1':unstable}))
    return res

def calc(q):
    trials=load('mask_cell_fits')
    records=[];detailed=[]
    for kind in ['main','strict','grid']:
        z=trials[trials.variant==kind].copy()
        obs,n,stars=solve(q,kind)
        obs=obs.rename(columns={'observed':'value','count':'compared'})
        t=z.merge(obs.reset_index(),on='cell',validate='1:1').sort_values('cell').reset_index(drop=True)
        assert len(t)==len(z)==len(obs)
        t['value']-=t.groupby(['fov','row']).value.transform('mean')
        detailed.append(t.copy())
        draws=rerank(q,t) if kind=='main' else None
        for field,r in [('both',t),('first',t[t.fov==1]),('second',t[t.fov==2])]:
            b=r.row+10*r.fov
            y=r.value.values
            if draws is not None:
                m=rankdata(draws[r.index],axis=0)
                m-=m.mean(0);m/=np.linalg.norm(m,axis=0)
            for col in RESPONSE+['observed']:
                for mode in ['same','swapped']:
                    if mode=='swapped':
                        x=t.set_index('cell').loc[r['cell']%100+(3-r.fov)*100,col].values
                    else:x=r[col].values
                    rho,pr=vectorized_null(x,y,b.values,637901)
                    omit=[spearmanr(x[r.row!=j],y[r.row!=j])[0] for j in np.arange(1,8)]
                    lo=hi=np.nan
                    if draws is not None:
                        u=rankdata(x);u-=u.mean();u/=np.linalg.norm(u)
                        results=u@m
                        np.testing.assert_allclose(results[0],rho,atol=1.e-6)
                        lo,hi=np.quantile(results[1:],[.025,.975])
                    records.append(dict(variant=kind,field=field,mode=mode,model=col,windows=n,stars=stars,
                        cells=len(r),fewest=int(r.compared.min()),rho=rho,shuffle=pr,lo=lo,hi=hi,
                        row_min=min(omit),row_max=max(omit),agree=int(np.sum(x*y>0)),rms0=np.sqrt(np.mean(y*y)),
                        rms1=np.sqrt(np.mean((x-y)**2)),rms_model=np.sqrt(np.mean(x*x))))
    save('replication_cells',pd.concat(detailed,ignore_index=True))
    s=save('replication_tests',records)
    print(s.query('variant=="main" and field=="both"').round(3).to_string(index=False))
if __name__=='__main__':calc(unpack('replication') if '--reuse' in sys.argv else extract())
