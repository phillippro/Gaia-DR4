"""Investigate the anomalous delta Pav night using public DACE reductions.

Match exposure times without using RV values. Keep the same data once.
Original RVBank velocities and the DACE values have different zero points.
The DACE check is exploratory. Several stars have grossly deviant POSTDRS
values even among quality-accepted observations. Do not replace the main data.
"""
from paths import *
from spectra import extract_dace,nightly,viz,NAMES
from velocities import fixed,robust,nuis
from kepler import unit_rv
from scipy.spatial import cKDTree
from scipy.optimize import minimize

def common(hd):
    data=extract_dace(hd)
    a=data[data.drs_qc & data.is_latest_drs & (data.rv_err>0)&np.isfinite(data.rv)&
        (data.source_product_file_ext=='POSTDRS_A')&data.instrument_name.isin(['HARPS03','HARPS15'])].copy()
    a=a.sort_values('rjd').reset_index(drop=True)
    b=viz('rvbank_'+NAMES[hd])
    b=b[(b.Flag==0)&(b.e_DRVmlcnzp>0)&np.isfinite(b.DRVmlcnzp+b.BJD)].sort_values('BJD').reset_index(drop=True)
    sep,j=cKDTree(a.rjd.to_numpy()[:,None]).query((b.BJD.to_numpy()-2400000.)[:,None],k=2)
    ok=(sep[:,0]*86400.<=2)&(sep[:,1]*86400.>2.)
    w=b[ok]
    v=a.iloc[j[ok,0]].copy()
    assert v.rv_id.is_unique
    z=pd.DataFrame(dict(HD=hd,t=w.BJD.values,diff_seconds=86400.*(w.BJD.values-2400000.-v.rjd.values),
        era=(v.instrument_name+'_'+v.ccf_mask).values,night=np.floor(w.BJD).astype(int).values,
        RVBank=w.DRVmlcnzp.values,s1=w.e_DRVmlcnzp.values,DACE=v.rv.values,s2=v.rv_err.values))
    for key in ['RVBank','DACE']:
        z[key+'_centered']=z[key]-z.groupby('era')[key].transform('median')
    return z,dict(HD=hd,rvbank=len(b),dace=len(a),pairs=len(z),max_seconds=abs(z.diff_seconds).max(),
                  d_extreme=(abs(z.DACE_centered)>1000).sum(),r_extreme=(abs(z.RVBank_centered)>1000).sum())
def robust_t(d,r):
    # Robust starts at the per-era medians. Fit the same t4 location law as in
    # velocities.py, with repeated starts to cover gross reductions failures.
    X=nuis(d)
    u=unit_rv(d.t.values,r)
    F=np.c_[X,u]
    y=d.rv.values
    err=d.sigma.values
    b0=np.array([np.median(y[x>0.]) for x in X.T])
    def fun(b):
        dev=y-F@b[:-1]
        s=np.exp(2*b[-1])
        v=err**2+s
        r2=dev**2/v
        w=5./(4.+r2)
        ll=.5*np.sum(np.log(v)+5.*np.log1p(r2/4))
        return ll,np.r_[-F.T@(w*dev/v),np.sum((1.-w*r2)*s/v)]
    vals=[minimize(fun,np.r_[b0,0.,np.log(j)],method='L-BFGS-B',jac=True,bounds=[(None,None)]*F.shape[1]+[(-10.,20.)],
                     options=dict(ftol=1e-14,gtol=1e-9,maxiter=1000)) for j in [1.,20.,2000.]]
    best=min(vals,key=lambda x:x.fun)
    assert best.success or max(abs(best.jac))<1.e-3
    return best.x[-2],np.exp(best.x[-1])
def main():
    info=[];points=[];tests=[];nights=[]
    cases=out('orbits')
    for label,(h,hd,sid) in PILOTS.items():
        z,stat=common(hd)
        info.append(stat)
        points.append(z[(z.HD==190248)&(z.night==2457641)])
        for stream,e in [('RVBank','s1'),('DACE','s2')]:
            data=z.rename(columns={stream:'rv',e:'sigma'})
            d=nightly(data,hd,stream+'_shared')
            nights.append(d)
            for r in cases[cases.HD==hd].itertuples():
                x,_=fixed(d,r,extras=False)
                b,j=robust_t(d,r)
                tests.append(dict(stream=stream,t4_K=b,t4_jitter=j,**x))
        print(label,stat)
    ev=save('delta_exposures',pd.concat(points,ignore_index=True),16)
    assert len(ev)==6 and abs(ev.diff_seconds).max()<.5
    save('shared_harps',info);save('shared_nights',pd.concat(nights,ignore_index=True),17)
    a=save('shared_fits',tests)
    print(a[['label','stream','N','b','se','t4_K','t4_jitter']].round(2).to_string(index=False))
if __name__=='__main__':main()

