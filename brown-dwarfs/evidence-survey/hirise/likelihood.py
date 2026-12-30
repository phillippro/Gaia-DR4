"""Compress the actual off-axis H1567 spectral profiles for a sensitivity test.

Keep the whole velocity curve, rather than treating a local cross-correlation
maximum as a measured velocity. An unknown nonnegative H-band line contribution
is integrated independently for each night. These are deliberately approximate
conditional scores. The wavelength transfer and target identity are uncertain.
Each transmission mask and comparison aperture is a separate test.
"""
from search import *
from scipy.special import log_ndtr
def compress(tag,cut):
    data=list(measurements(tag,cut))
    nights=np.array([int(float(r['mjd'])) for r,dy,c in data])
    spectra=[gridify([(x,y[:7],w[:7]) for x,y,w in c]) for r,dy,c in data]
    targets=[]
    a=ref()
    for name,v,q in objects(a):
        y=np.stack([curves(k,q) for k in spectra])
        # Exposure, extraction, segment, statistic, RV.
        targets.append(y.sum(2)[:,:,:2])
    labels=['%s_%02d'%(name,v) for name,v,q in objects(a)]
    values=np.stack(targets,1)
    assert np.isfinite(values).all()
    rows=[];pack=[]
    for day in np.unique(nights):
        x=values[nights==day].sum(0)
        G,H=x.transpose(2,0,1,3)
        assert H.min()>0.
        z=G/np.sqrt(H)
        u=(abs(vel)>75.)&(abs(vel)<315.)
        bias=np.median(z[...,u],axis=-1,keepdims=True)
        rms=1.4826*np.median(abs(z[...,u]-bias),axis=-1,keepdims=True)
        weight=np.maximum(1.,rms)
        # Recenter far from the system and never upweight by an off-line fit.
        b=(z-bias)*np.sqrt(H)/weight**2
        h=H/weight**2
        for j,k in enumerate(labels):
            for r in range(x.shape[1]):
                p=z[j,r]
                best=np.flatnonzero(abs(vel)<=45.)
                t=best[p[best].argmax()]
                rows.append(dict(tag=tag,mjd=day,mask=cut,template=k,aperture=r,n=int(sum(nights==day)),
                    rms=rms[j,r,0],scale=weight[j,r,0],baseline=bias[j,r,0],peak=vel[t],
                    height=b[j,r,t]/np.sqrt(h[j,r,t]),frac=b[j,r,t]/h[j,r,t],frac_err=1./np.sqrt(h[j,r,t])))
        pack.append(np.stack([b,h],-2))
    return np.stack(pack),labels,rows,np.unique(nights)
def run():
    # Only the central extraction and the closest two comparison apertures
    # need to enter the orbit calculation. Save every control maximum.
    stats=[];channels={}
    for tag in ['early24','sepB','apr4','apr5']:
        for cut in [.90,.97]:
            y,l,r,t=compress(tag,cut)
            keep=abs(vel)<=90.
            v=y[:,:,:3,:,keep]
            assert v.shape[1:]==(6,3,2,int(keep.sum())),v.shape
            for p,q in zip(t,v):channels['n%d_%d'%(p,round(cut*100))]=q
            stats.extend(r)
            print(tag,cut,y.shape,flush=True)
    save('profile_check.csv',stats)
    np.savez_compressed(D/'profile.npz',vel=vel[keep],labels=np.asarray(l),**channels)
if __name__=='__main__':run()
