"""Independent-star prediction of the annual template in tau Ceti.

Additive corrections are in microarcseconds. Every model and every input
position is retained, and the sky fit is repeated for each withheld group.
"""
from scans import *
from levels import huber
from external import matrix
from focal import joined,sample_ccd
from phase_check import fitpredict
sys.path.insert(0,str(ROOT))
from orbit_check import prediction, residual, rowargs

def curves():
    t=load('stars')
    d=load('levels').query('selection=="sat"').merge(t[['sid','role','G','g_model','nu']],on='sid')
    train=d.query('role=="field" and G<5').copy()
    assert len(train)==391 and TAU not in set(train.source_id)
    tau=d[d.source_id==TAU].iloc[0]
    X=matrix(train.g_model,train.nu)
    x=matrix(np.array([tau.g_model]),np.array([tau.nu]))[0]
    a={}
    for key in ['common','delta','single']:
        for name,n in [('line',4),('curve',5)]:
            a[key+'_'+name]=float(x[:n]@huber(X[:,:n],train[key].values))
    point=load('held_magnitude').query('selection=="sat" and role=="case" and var=="g_model"')
    for key in ['common','delta','single']:
        for name in ['line','curve']:
            np.testing.assert_allclose(a[key+'_'+name],point.loc[point.quantity==key,name].iloc[0],atol=1.e-5)
    return train,X,x,a

def predict_boot(X,Y,x,seed=2738,B=1500):
    n=len(X);m=X.shape[1]
    rng=np.random.default_rng(seed)
    counts=rng.multinomial(n,np.ones(n)/n,size=B)
    XX=(X[:,:,None]*X[:,None,:]).reshape(n,m*m)
    out=[]
    for y in Y.T:
        XY=X*y[:,None]
        def solve(w):
            return np.linalg.solve((w@XX).reshape(-1,m,m),(w@XY)[:,:,None])[:,:,0]
        b=solve(counts)
        for j in range(75):
            beta=solve(counts*np.minimum(1.,150./np.maximum(1.e-12,abs(y-b@X.T))))
            diff=np.abs((beta-b)@x)
            b=beta
            if diff.max()<.001:break
        assert diff.max()<.02,diff.max()
        out.append(b@x)
    return np.column_stack(out)

def rms(y,ax=0):return np.sqrt((y*y).mean(axis=ax))
def run():
    train,u,h,pred=curves()
    print('Transfer',pred)
    t,v,d=read()
    q=fitpredict(sample_ccd(joined(t,v,d)).query('G<5'))
    tau=q[q.source_id==TAU].sort_values(['idx','af'])
    iv=tau.idx.values
    tv=v[v.sid==0]
    assert len(tv)==59 and len(tau)==522 and tv.group.nunique()==30
    ccd=tab(ROOT/'out/tau_ccd.tsv')
    assert np.array_equal(tv.transit_id.iloc[iv],ccd.transit_id) and np.array_equal(tau.af.values,ccd.af_index.values)
    X=tv[SKY].to_numpy()
    sky=ccd[['east','north','mu_e','mu_n','pf']].to_numpy()
    y=ccd.al_mas.values
    groups=tv.group.values
    case=tab(ROOT/'out/orbits.tsv').query('source_id==@TAU').iloc[0]
    template=prediction(tv.year.values,X,*rowargs(case))
    f=tv.fov.values-1.5
    z0=pred['common_curve']*np.ones(len(f))
    z1=pred['delta_curve']*f
    phase=tau.vary_same.values
    sig=ccd.sigma_mas.values
    w=sig**-2/np.bincount(iv,sig**-2)[iv]
    pos=np.full((len(tv),9),-1,dtype=int)
    pos[iv,tau.af.values-1]=np.arange(len(y))
    def reduce(keep):
        # Median and fixed inverse-variance average on identical accepted observations.
        b=np.linalg.lstsq(sky[keep],y[keep],rcond=None)[0]
        r=(y-sky@b)*1000.
        a=np.c_[r,r-phase]
        med=np.nanmedian(np.where(pos[:,:,None]>=0,a[pos],np.nan),axis=1)
        mean=np.c_[np.bincount(iv,w*r),np.bincount(iv,w*(r-phase))]
        def models(v):
            raw,ph=v.T
            return np.column_stack([raw,raw-pred['common_line']-f*pred['delta_line'],raw-z0,
                       raw-z1,raw-z0-z1,ph,ph-z0-z1])
        return np.column_stack([models(med),models(mean)])
    names=['raw','line','common','contrast','combined','phase','combined_phase']
    meta=[(method,name) for method in ('median','weighted') for name in names]
    Y=reduce(np.ones(len(iv),bool))
    np.testing.assert_allclose(Y[:,0],tv.orig,atol=1.e-4)
    np.testing.assert_allclose(Y[:,len(names)],tv.orig_weighted,atol=1.e-4)
    W=residual(X,Y)
    O=residual(X,template)
    F=residual(X,np.c_[np.ones(len(f)),f])
    den=O@O
    scale=O@W/den
    co=np.linalg.lstsq(np.c_[X,np.ones(len(f)),f],Y,rcond=None)[0]
    ss=np.linalg.lstsq(np.c_[X,np.ones(len(f))],Y,rcond=None)[0]
    # Derive the separate contributions algebraically as a check on direct subtraction.
    np.testing.assert_allclose(scale[0]-scale[4],(O@F/den)@np.array([pred['common_curve'],pred['delta_curve']]),atol=1.e-9)
    B=np.zeros_like(Y);Ocv=np.zeros(len(f));Acv=np.zeros_like(F)
    Fcv=np.zeros_like(Y)
    for k in np.unique(groups):
        test=groups==k
        yfold=reduce(~test[iv])
        rhs=np.column_stack([yfold,template,np.ones(len(f)),f])
        b=np.linalg.lstsq(X[~test],rhs[~test],rcond=None)[0]
        outcome=(rhs-X@b)[test]
        B[test]=outcome[:,:Y.shape[1]]
        Ocv[test]=outcome[:,Y.shape[1]]
        Acv[test]=outcome[:,-2:]
        Z=np.c_[X,template]
        a=np.linalg.lstsq(Z[~test],yfold[~test],rcond=None)[0]
        Fcv[test]=yfold[test]-Z[test]@a
    records=[];track=[]
    for j,(meth,key) in enumerate(meta):
        rec=dict(method=meth,recipe=key,scale=scale[j],constant=ss[5,j],common=co[5,j],contrast=co[6,j],
                rms=rms(W[:,j]),cv_base=rms(B[:,j]),cv_fixed=rms(B[:,j]-Ocv),cv_signed=rms(Fcv[:,j]),
                gain=rms(B[:,j])-rms(B[:,j]-Ocv),gain_signed=rms(B[:,j])-rms(Fcv[:,j]))
        records.append(rec)
        track.append(pd.DataFrame(dict(method=meth,recipe=key,transit_id=tv.transit_id,year=tv.year+2017.5,group=groups,
                  field=f+1.5,raw_orbit=template,projected_orbit=O,position=Y[:,j],residual=W[:,j],
                  base=B[:,j],fixed=B[:,j]-Ocv,signed=Fcv[:,j],predicted_common=z0,predicted_difference=z1)))
    r=save('tau_effect',records)
    save('tau_track',pd.concat(track,ignore_index=True))
    ref=tab(ROOT/'out/named_astrometry.tsv').query('label=="Tau Ceti" and mode=="frozen" and nuisance=="five" and model=="raw"')
    for row in ref.itertuples():
        o=r[(r.recipe=='raw')&(r.method==row.method)].iloc[0]
        np.testing.assert_allclose([o.scale,o.cv_base,o.cv_fixed,o.cv_signed],[row.scale,row.base,row.fixed,row.signed],atol=.0002)
    print(r[r.method=='median'].round(3).to_string(index=False))
    draws=predict_boot(u,train[['common','delta']].values,h)
    # Separately show training-only variation and the extra effect of sampling
    # target time groups. Block resampling is conditional on the initial CCD fit.
    b=draws.shape[0]
    rng=np.random.default_rng(443232)
    gcount=len(np.unique(groups))
    R=rng.multinomial(gcount,np.ones(gcount)/gcount,size=b)[:,groups-1]
    Z=np.c_[X,template]
    target=Y[:,0]-draws@np.c_[np.ones(len(f)),f].T
    joint=np.linalg.solve(np.einsum('ij,ik,il->jkl',R.T,Z,Z,optimize=True),
                                ((R*target)@Z)[:,:,None])[:,-1,0]
    # For validation losses, do not recompute folds in this resampling.
    idxs={}
    for status,K in [('calibrator',np.ones_like(R)),('calibrator_time',R)]:
        m=np.sqrt((K*(B[:,0]-draws@Acv.T)**2).sum(1)/K.sum(1))
        o=np.sqrt((K*(B[:,0]-draws@Acv.T-Ocv)**2).sum(1)/K.sum(1))
        idxs[status+'_fixed_gain']=m-o
    after=scale[0]-draws@(F.T@O/den)
    totals=[]
    for label,val in dict(common=draws[:,0],delta=draws[:,1],model_scale=scale[0]-after,
                          residual_scale=after,group_scale=joint,**idxs).items():
        a,b1,c=np.quantile(val,[.025,.5,.975])
        totals.append(dict(quantity=label,n=len(val),median=b1,lo=a,hi=c))
    print(save('tau_uncertainty',totals).round(3).to_string(index=False))
if __name__=='__main__':run()
