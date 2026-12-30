"""Tabulate the whole GRAVITY likelihood, with an unknown registration floor.

A positive flux is marginalized with the same half-normal prior as in modes.
Each tile is a probability density on the sky normalized once, convolved
with a zero-mean 2D Gaussian of rms sigma per axis. A constant uniform branch
is mixed in by the likelihood evaluator. No fitted orbit enters the map.
"""
from held_c import *
from scipy import fft
from scipy.ndimage import fourier_gaussian
import os
ROOT=D/'outputs'/'tiles'
def token(hd,n,case):return str(hd)+'_'+n+'_'+case
def make(hd,night,case='main',bottom=.2,factor=2,ng=25):
    t0=time.time()
    ROOT.mkdir(exist_ok=True,parents=True)
    token0=token(hd,night,case)
    label,s=model(hd,night,0);radius=s.radius;box=2*radius
    info=read(OUT/('solutions_%s_%s.csv'%(night,label)))[0]
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    use='hot' if case=='hot' else 'main'
    choices=[c for c in spec(hd,v) if c[0]==use]
    (_,a,var),=choices
    if case=='sharp':bottom=.10;factor=1
    if case=='fine':ng=33
    pitch=.115 if case=='fine' else .15
    # The exceptionally bright 60127 B peak has a formal minor axis
    # of order 0.01 mas. Use a sub-0.016 mas integration step and refine.
    if case in ('dense','precise','tight'):
        assert night in ('60127','60146','60834','59453') or (hd=='h206' and night in ('60516','60515','60509','60461','60485','58708'))
        pitch=.06 if case!='precise' else .047
        factor=4 if case!='tight' else 2
        bottom=.10 if case=='tight' else .20
    grids,h=build(s,pitch,choices)
    z=smooth(grids[0]);q=4
    fine=resample(z,q);ln=logsumexp(fine);fine-=ln;np.exp(fine,out=fine)
    hh=h/q;n=len(fine)
    assert n%factor==0
    m=n//factor;step=hh*factor
    rng=np.random.default_rng(584743)
    axis=(np.arange(n)+.5)*hh-radius
    peak=s.origin+axis[np.array(np.unravel_index(fine.argmax(),fine.shape))[::-1]]
    edge=int(1./hh);miss=1.-fine[edge:-edge,edge:-edge].sum()
    print(token0,n,h,m,step,peak,miss,time.time()-t0,flush=True)
    # Off-node checks of interpolated complex-visibility likelihood.
    xx=rng.uniform(-radius+1.,radius-1.,(240,2))
    xx=np.r_[xx,peak-s.origin+rng.normal(0,.7,(100,2))]
    xx=xx[(abs(xx)<radius-.5).all(1)]
    N,B=totals(s,xx+s.origin)
    e0=abs(at(z,(xx/h+.5*len(z)-.5).T)-logbf(N,B,a,var))
    tabulate(hd,night,case,label,s,info,use,var,a,bottom,ng,factor,axis,fine,ln,e0,t0,rng)
def tabulate(hd,night,case,label,s,info,use,var,a,bottom,ng,factor,axis,fine,ln,e0,t0,rng,extra=None):
    token0=token(hd,night,case)
    radius=s.radius;box=2*radius;n=len(axis)
    assert n%factor==0 and fine.shape==(n,n)
    assert abs(fine.sum()-1)<1.e-9 and fine.min()>=0.
    hh=box/n;m=n//factor;step=hh*factor
    peak=s.origin+axis[np.array(np.unravel_index(fine.argmax(),fine.shape))[::-1]]
    edge=int(1./hh);miss=1.-fine[edge:-edge,edge:-edge].sum()
    # Padding ensures the nearest spurious periodic copy is >10 sigma
    # from any in-field point for every allowed registration width.
    smax=np.hypot(3.,bottom)
    lo,hi=np.log([bottom,smax]);ls=lo+np.arange(-3,ng+3)*(hi-lo)/(ng-1)
    widths=np.exp(ls);ng=len(ls)
    pad=fft.next_fast_len(n+int(10.2*widths[-1]/hh))
    transform=fft.rfft2(fine,s=(pad,pad))
    # Store values at pixel centres of the output lattice. Even decimation
    # uses the first fine pixel in each pair. The half-pixel offset is kept.
    zero=axis[0]+s.origin
    coeff=np.empty((ng,m,m),np.float32);bg=box**2/hh**2
    norms=[]
    for i,w in enumerate(widths):
        mass=fft.irfft2(fourier_gaussian(transform,w/hh,n=pad),s=(pad,pad))
        norms.append(mass[:n,:n].sum())
        coeff[i]=np.log(np.maximum(mass[:n:factor,:n:factor]*bg,np.exp(-24.)))
    del transform,mass
    # Cubic cardinal B splines in log sigma, north, east. Float32 storage.
    spline_filter(coeff,order=3,output=coeff,mode='reflect')
    # Compare the trivariate approximation with a *direct*, nonperiodic
    # sum over the original positive fine-mesh probability. Use the same
    # failure fraction for out-of-footprint integration on every map.
    a0=rng.choice(fine.size,480,p=fine.ravel());mu=axis[np.array(np.unravel_index(a0,fine.shape))[::-1]].T
    t=np.r_[rng.uniform(lo,hi,400),np.repeat([lo,hi],40)]
    r=mu+rng.normal(size=mu.shape)*np.exp(t[:,None])*rng.uniform(.1,4.,(len(mu),1))
    r[:40]=rng.uniform(-.97*radius,.97*radius,(40,2))
    good=(abs(r)<radius-.45).all(axis=1)
    r=r[good];t=t[good];ww=np.exp(t)
    uv=np.c_[(t-ls[0])/(ls[1]-ls[0]),((r-axis[0])/step)[:,::-1]]
    pred=map_coordinates(coeff,uv.T,order=3,mode='reflect',prefilter=False,output=np.float64)
    truth=[]
    for j in range(0,len(r),128):
        scaled=(axis[None,:,None]-r[j:j+128,None,:])/ww[j:j+128,None,None]
        ker=np.exp(-.5*scaled**2)/np.sqrt(2.*np.pi)*box/ww[j:j+128,None,None]
        truth.extend(((ker[:,:,1]@fine)*ker[:,:,0]).sum(1))
    delta=abs(np.log(.01+.99*np.array(truth))-np.logaddexp(np.log(.01),np.log(.99)+pred))
    stamp=dict(hd=hd,night=night,case=case,label=label,prior=use,variance=var,scale=a,
       mjd=float(info['avg_epoch']),radius=radius,edge1=miss,xpeak=peak[0],ypeak=peak[1],
       E0=zero[0],N0=zero[1],E=s.origin[0],N=s.origin[1],step=step,side=m,sw=ng,logmin=ls[0],
       dlog=ls[1]-ls[0],minimum=bottom,mesh=hh,lognorm=ln+2.*np.log(hh),field_ln=ln-2*np.log(n),
       mass_min=min(norms),mass_max=max(norms),grid_max=max(e0),grid_p95=np.quantile(e0,.95),
       n=len(t),p95=np.quantile(delta,.95),p99=np.quantile(delta,.99),worst=max(delta),
       mean_abs=delta.mean(),dt=time.time()-t0)
    if extra:stamp.update(extra)
    print(stamp,flush=True)
    save('tile_'+token0,[stamp])
    tmp=ROOT/(token0+'.part')
    with open(tmp,'wb') as f:np.save(f,coeff)
    tmp.replace(ROOT/(token0+'.npy'))
if __name__=='__main__':make(*sys.argv[1:])
