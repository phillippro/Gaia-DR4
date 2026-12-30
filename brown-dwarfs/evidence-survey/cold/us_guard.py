"""A quality control independent of the loss on the B response vector.

Prefer cadences with actual field matches. Account for covariance of
difference-image residuals in addition to the dispersion of individual
pixels. Fit the spatial covariance on separate time blocks. The primary
test (null6) uses the original independence assumptions.
"""
from us_map import *
from us_bls import contiguous
def operator(s):
    # Variation of the residual shared by neighboring pixels depends
    # on stellar PSF mismatch. Scale pixels by their measured noise and
    # a weak flux-dependent floor, then estimate the correlation.
    X=s.r0;n,npix=X.shape
    std=np.hypot(s.d['sd'],np.hypot(1.9,.003*abs(s.raw)))
    scale=X/std
    t=s.t
    corr=np.empty_like(X);err=np.zeros(n);chi=np.zeros(n)
    row=s.d['x'];col=s.d['y']
    plane=np.broadcast_to(np.c_[np.ones(npix),row-5.,col-5.],(n,npix,3))
    Z=np.concatenate([s.PrB[:,:,None],plane,s.pbar[:,:,None],s.q['H']/1.e5],axis=2)
    size=Z.shape[-1]
    w=np.arange(n)*8//n
    g=good(s)
    for k0 in np.unique(w):
        ix=w==k0
        train=(~ix)&g&((t<t[ix].min()-.55)|(t>t[ix].max()+.55))
        Q=scale[train]
        # Robust spatial covariance with ridge regularization.
        C=np.eye(npix)
        for j in range(6):
            u=np.sum((Q@np.linalg.inv(C))*Q,axis=1)/npix
            weights=np.minimum(1.,1.7/u)
            C=(Q.T*weights)@Q/weights.sum()+np.eye(npix)*.30
        L=np.linalg.inv(np.linalg.cholesky(C))
        M=(L@np.eye(npix))
        B=Z[ix]/std[ix,:,None]
        Y=M@B
        H=np.linalg.inv(Y.transpose(0,2,1)@Y)@Y.transpose(0,2,1)
        b=(H@M)[:,0,:]/std[ix]
        corr[ix]=b
        err[ix]=np.sqrt(np.sum(H[:,0,:]**2,axis=1))
        y=scale[ix]@M.T
        resid=y-((Y@H)@y[:,:,None])[:,:,0]
        chi[ix]=np.sqrt(np.sum(resid*resid,axis=1)/(npix-size))
    assert max(abs(s.test(corr,s.PrB)-1.))<1.e-8
    assert max(abs(s.test(corr,s.pbar)))<1.e-8
    return corr,err,chi
def support(s,K):
    # Core flux ratios, dropping the pixels closest to B. Dividing by
    # the sum of the same core mitigates any flux change at A.
    x=s.d['x'];y=s.d['y'];a=(x>=4)&(x<=7)&(y>=4)&(y<=6)&~((x>=6)&(y==6))
    f=s.raw[:,a]
    Z=f/f.sum(1)[:,None]
    d=cKDTree(Z)
    h,j=d.query(Z,k=K)
    h[abs(s.t[j]-s.t[:,None])<.55]=np.inf
    return np.min(h,axis=1)
def calibrate(s,mode):
    R,e,q=operator(s)
    h=support(s,100)
    # Independent flags. Compare the unmodified statistic on these
    # same timestamps to a statistic with a learned spatial covariance.
    g=good(s);a=med(q[g]);b=mad(q[g]);c=med(h[g]);u=mad(h[g])
    mask=(q<a+5.*b)&(h<c+5.*u)&g
    time=s.t;Z=s.test(R,s.r0)
    original=vals(s)
    U,_=s.operator('core')
    o=[]
    for k,z0 in [('fixed',g),('keep',mask)]:
        for j,val in [('cov',Z),('fixed',original['core'])]:
            r=stats(j,time,val,z0)
            r.update(case=k,mode=mode,chip=med(q[g]),chimax=a+5.*b,nn=med(h[g]),nnmax=c+5.*u)
            o.append(r)
    out=[];fig=[]
    tag=K/'boxes'
    for case in ('null6','shield','rich'):
        p=rd(tag/f'scan_{case}_core_main_2.csv')[0]
        jd,dur,P0=[float(p[k])for k in ['epoch','duration','P']]
        z=(time-jd)/P0;cyc=np.rint(z)
        for i in np.unique(cyc):
            in0=(abs(z-i)*P0<.5*dur)
            if not in0.any():continue
            ix=(in0&g)
            side=(abs(z-i)*P0<.50)&(abs(z-i)*P0>.18)&g
            rec=dict(mode=mode,candidate=case,cycle=int(i),t=jd+i*P0,n=in0.sum(),n0=ix.sum(),n1=(in0&mask).sum(),near=side.sum())
            fields=dict(total=s.total,rawB=s.d['F'][:,s.d['mB']].sum(1),core=original['core'],cov=Z,spatial=q,dist=h,
                        shift=s.q['c'][:,2],shiftY=s.q['c'][:,3],psf=s.q['cost'],rms=np.linalg.norm(s.r0,axis=1))
            for k,w in fields.items():
                rec[k]=med(w[ix])if ix.any()else ''
                rec[k+'Side']=med(w[side]) if side.any()else ''
            out.append(rec)
            if ix.any() and mode=='null6':
                for v in np.flatnonzero(ix):
                    for l,(x,y)in enumerate(zip(s.d['x'],s.d['y'])):
                        fig.append(dict(cadence=s.d['cad'][v],t=time[v],candidate=case,cycle=int(i),col=x,row=y,pixel=s.d['F'][v,l],
                              residual=s.r0[v,l],PSFA=s.PrA[v,l],PSFB=s.PrB[v,l],control=int(mask[v])))
    save(SP/f'events_{mode}.csv',out)
    if fig:save(SP/'event_pixels.csv',fig)
    save(SP/f'guard_{mode}.csv',o)
    print(mode,len(q),g.sum(),a+5.*b,c+5.*u,mask.sum(),mad(Z[mask]),mad(original['core'][mask]),flush=True)
    for suffix,G,r in [('Cov',mask,R),('Cut',mask,U)]:
        name=mode+suffix
        y=s.test(r,s.r0)
        sd=np.sqrt(np.sum((r*s.d['sd'])**2,axis=1))
        np.savez_compressed(TEMP/f'curve_{name}.npz',t=time,cad=s.d['cad'],total=s.total,q=G,core=y,coreerr=sd,
           cov=Z,original=original['core'],spatial=q,dist=h)
        np.savez_compressed(TEMP/f'operator_{name}.npz',U=r,mask=G)
if __name__=='__main__':
    m=sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    calibrate(Visit(m),m)
