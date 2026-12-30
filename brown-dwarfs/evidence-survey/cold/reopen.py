"""Reopen every quality-zero FFI of J1316 with a finite central stamp.

The six complete windows in the primary mask remain the discovery
subset. Keep the high-sky windows separate. All stages use a new
output directory. The supplied image errors and a blank-pixel
diagnostic quantify the changing shot noise.
"""
from wide_native import *
from dip_external import P14,E14,W14
from dip_native import events
R=OUT/'reopen'
def release(s,meta,h,original,parameters,checks,weights,SK,Z,Y,E,finite,use,far,H,ids,F,sig,near):
    # All source responses include the faint neighbour. The sky
    # pixels and principal components are orthogonal to each response.
    m=np.asarray(weights)
    t=h['t'];dt=h['dt'];n=len(t)
    err=np.nanmedian(E[:,finite],axis=0)
    level=np.median(E[:,finite]/err,axis=1)
    # Fit the same nuisance columns to the complete stamp. A signed
    # injection in the B template changes only the specified star.
    v=np.abs(Z@H-np.eye(H.shape[1])).max()
    assert v<1.e-6
    flag=original.astype(bool)
    cols=np.array([h['models'].index(j)for j in ['small','curve','both','near']])
    SX=m[cols,1]
    effective=np.sqrt((E[:,use].astype(float)**2)@(SX[:,use]**2).T)
    assert np.all(effective>0.)
    # Check the effect of changing the detector mask on the original
    # B timeline. Only the DC offset can differ for the small model.
    tag='w33_'+str(s)
    with np.load(WORK/f'flux_{tag}_full.npz')as z:
        y=z['y'][:,1]
    err0=np.ptp(h['data'][:,0,1]-y)
    assert err0<5.e-4
    # Reconstruct fitted residuals without reusing target pixels in
    # the instrument-only variance estimate. Reflect both the original
    # and the wider definition of the blank sky.
    res=Y[:,far]-(Y@Z.T)@H[far].T
    blank=mad(res/sig[far],axis=1)
    thr=np.median(blank[flag])
    sky=parameters[:,2]
    qc=np.c_[level,blank/np.maximum(thr,.001),parameters[:,[0,1,2,3,4,5]]]
    # Only a real dip is injected. Verify both the flux and leakage
    # checks with the raw detector offsets for the full event series.
    d0=abs((t-E14+P14/2.)%P14-P14/2.)
    d=np.clip((.5*W14+.5*dt-d0)/dt,0.,1.)
    injected=Y-2.*d[:,None]*H[:,1]
    test=max(abs((injected@Z.T-Y@Z.T)+2.*d[:,None]*np.eye(len(Z))[1]).ravel())
    test=max(test,max(abs((injected-Y)@SK.T).ravel()))
    assert test<1.e-5
    meta.update(kept=int(sum(original)),new=n-sum(original),error_raw=v,raw_response=test,small_check=err0,
       median_blank=thr,extreme=np.max(abs(sky)),stars=len(ids))
    coverage=[]
    for name,number,c,w,r in events(s,t):
        ok=abs(t-c)<w/2.
        if not any(ok):continue
        bright=sky[ok]
        coverage.append(dict(sector=s,name=name,cycle=number,centre=c,n=sum(ok),old=sum(ok&original),
             coverage=sum(ok)*dt/w,duration=w*24.,left=sum((t<c-w/2.)&(t>c-.52))*dt*24.,
             right=sum((t>c+w/2.)&(t<c+.52))*dt*24.,new=int(not any(ok&original)),
             sky=np.median(bright),sky_ratio=np.median(level[ok])/np.median(level[flag]),
             blank_ratio=np.median(blank[ok])/thr,noise=np.median(effective[ok,-1]),
             nominal=np.median(effective[flag,-1]),peak=np.max(parameters[ok,5])))
    # Store small enough time series to replay the analysis without
    # rereading FITS. Preserve all selected rows including extremes.
    h.update(original=original,diagnostics=qc.astype('f4'),errors=effective.astype('f4'),col=cols)
    np.savez_compressed(R/f'all_{s}.npz',**h)
    save(R/f'status_{s}.csv',[meta]);save(R/f'mask_{s}.csv',coverage)
    save(R/f'fit_{s}.csv',checks)
    print(s,n,sum(original),[f"{r['cycle']}:{r['old']}/{r['n']}"for r in coverage],test,flush=True)
if __name__=='__main__':
    R.mkdir(exist_ok=True)
    eph=ephemeris()
    for s in map(int,sys.argv[2:]):reduce(Path(sys.argv[1]),s,eph,untrimmed=release)
