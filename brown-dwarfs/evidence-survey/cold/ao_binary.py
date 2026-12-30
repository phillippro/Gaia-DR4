"""Fit two partially overlapping point sources in PC and NIRC2 wide fields.

The initial pair comes from local maxima. No prior orbital motion or
catalogue coordinate difference enters this search. Preserve failures,
including guide and low-count frames, rather than filling their positions.
"""
from select_list import *
import numpy as np
from scipy.ndimage import maximum_filter,median_filter,gaussian_filter
from scipy.optimize import least_squares
import sys,os
AO=P/'ao';D0=AO/'stamps';OUT=AO/'solutions'
y,x=np.mgrid[-21:22,-21:22];radius=np.hypot(x,y)
def detector(d,pc,wf2=False):
    field=np.nanmedian(d[radius>13.]);z=d-field
    std=1.4826*np.nanmedian(abs(z[radius>13.]))
    std=max(.01,std)
    # Guard against isolated CR defects, preserving compact binary cores.
    s=gaussian_filter(median_filter(np.nan_to_num(z),2),.78 if pc else .95)
    p=np.argwhere((s==maximum_filter(s,3 if wf2 else 5))&(radius<(10. if pc else 13.))&(s>1.5*std))
    if len(p)<2:return None
    sep=np.linalg.norm(p[:,None]-p[None],axis=-1)
    a=s[tuple(p.T)]
    t=np.where((sep>=(2. if wf2 else 4.))&(sep<=(6. if wf2 else 13.)),np.minimum.outer(a,a)**1.35/np.maximum.outer(a,a)**.35,0.)
    if not np.any(t):return None
    i,j=np.unravel_index(t.argmax(),t.shape)
    if a[j]>a[i]:i,j=j,i
    # Use maxima after a weak smoothing near the peaks. Subpixel fitting
    # is independent of these starting coordinates within +/-2.5 pixels.
    u=p[[i,j],::-1]-21.5
    peak=np.array([np.nanmax(z[(x-q)**2+(y-r)**2<=6.])for q,r in u])
    amp=max(1.,min(max(peak),8.*max(a[i],a[j])))
    return u,z/amp,std/amp,np.clip(peak/amp,.1,1.4),a[[i,j]]/std,amp
def fit(item,pc,model):
    u,d,sd,heights,dets,peak=item
    r0=3.5 if model=='core'else 6.0
    use=((np.hypot(x-u[0,0],y-u[0,1])<r0)|(np.hypot(x-u[1,0],y-u[1,1])<r0))&np.isfinite(d)
    xx=x[use];yy=y[use];obs=d[use]
    dx=np.array([-.375,-.125,.125,.375]) if model in ('area','free')else np.zeros(1)
    gx,gy=np.meshgrid(dx,dx)
    xx2=xx[:,None]+gx.ravel()
    yy2=yy[:,None]+gy.ravel()
    # Elliptical Moffat. Bounded ellipticity through the square of a
    # two-dimensional symmetric transform. Independent intensities,
    # common shape and local tilted sky. Integrate over the square pixel
    # explicitly in two variants to probe undersampling.
    def psf(rx,ry,w,e1,e2,k):
        a=(rx*(1.+e1)+ry*e2)/w
        b=(ry*(1.-e1)+rx*e2)/w
        t=(a*a+b*b)*4.*np.expm1(np.log(2.)/k)
        return ((1.+t)**(-k)).mean(axis=1)
    def value(b,mode=0):
        p,q,h,r,s,j,w,e,g,f,a,c=b[:12]
        k=b[12]if model=='free'else 8. if model=='gauss'else 2.25
        comp=h*psf(xx2-p,yy2-q,w,e,g,k)
        comp2=j*psf(xx2-r,yy2-s,w,e,g,k)
        return (0. if mode==1 else comp)+(0. if mode==2 else comp2)+f+a*xx+c*yy-obs
    l=np.array([*(u[0]-2.6),.02,*(u[1]-2.6),.02,.65,-.45,-.45,-1.,-.07,-.07])
    h=np.array([*(u[0]+2.6),4.,*(u[1]+2.6),4.,7.,.45,.45,1.,.07,.07])
    init=np.array([*u[0],heights[0],*u[1],heights[1],1.8 if pc else 2.3,0.,0.,0.,0.,0.])
    if model=='free':
        l=np.r_[l,1.1];h=np.r_[h,12.];init=np.r_[init,2.25]
    scale=max(sd*1.5,.025)
    m=least_squares(value,init,bounds=(l,h),f_scale=scale,loss='soft_l1',x_scale='jac',max_nfev=110,ftol=3.e-9)
    p,q,h1,r,s,h2,w,e,g=m.x[:9]
    residual=m.fun
    loss=lambda v:np.sum(np.hypot(scale,v)-scale)
    signal=loss(value(m.x,2))-loss(residual)
    signal2=loss(value(m.x,1))-loss(residual)
    # These are internal PSF diagnostics, not photometric errors or a
    # calibrated model-selection statistic.
    med=1.4826*np.median(abs(residual))
    scale0=max(med,sd)
    frac=2.*min(signal,signal2)/max(1.e-10,signal+signal2)
    x1,y1,x2,y2=p,q,r,s
    sep=np.hypot(x1-x2,y1-y2)
    high=min(h1,h2)/scale0
    return dict(valid=1,ok=int(m.success),x1=x1,y1=y1,x2=x2,y2=y2,z1=h1,z2=h2,w=w,
        e1=e,e2=g,dm=-2.5*np.log10(h2/h1),delta=sep,init=np.linalg.norm(u[1]-u[0]),
        snr=high,det1=dets[0],det2=dets[1],med=med,noise=sd,peak=peak,similar=frac,
        gain=min(signal,signal2),maxerr=max(abs(residual)),dev=max(abs(residual))/(h1+h2),
        h1=h1*peak,h2=h2*peak,cost=m.cost,loss=loss(residual),npix=len(residual),
        shift=max(np.linalg.norm(m.x[:2]-u[0]),np.linalg.norm(m.x[3:5]-u[1])))
def main():
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));k=sys.argv[1].split(',')[i]
    rows=rd(D0/f'{k}.csv');pc=k=='w02pc'
    with np.load(D0/f'{k}.npz')as v:
        raw=v['raw'].astype(float)
        corrected=raw if pc else raw-v['bg']
    assert len(raw)==len(rows)
    out=[]
    for idx,h in enumerate(rows):
        for op in (('moffat','core','gauss','area','free') if pc else ('moffat','core','gauss','area','free','raw')):
            p=dict(i=h['i'],idx=idx,model=op)
            t=detector(raw[idx] if op=='raw'else corrected[idx],pc,h['cam']=='wf2')
            if t is None:p.update(valid=0)
            else:p.update(fit(t,pc,op))
            if op=='moffat':print(k,h['i'],round(p.get('snr',0.),1),round(p.get('delta',-1.),2),flush=True)
            out.append(p)
    OUT.mkdir(exist_ok=True)
    save(OUT/f'w02_fit_{k}.csv',out,list(dict.fromkeys(v for r in out for v in r)))
if __name__=='__main__':main()
