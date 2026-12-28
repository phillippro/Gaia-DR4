"""Snow-line histories. The multiplier is applied before marginalizing over disk histories."""
from shared import *
from scipy.special import ndtr
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from functools import lru_cache

WIDTH=.075
MODELS={'small_grains':{},'grown_grains':dict(norm=1.6),'early':dict(t2=1.),
      'late':dict(t1=1.5),'delay':dict(t1=1.,t2=2.,delay=1.81*2/3),
      'inward':dict(move=.7),'dispersion':dict(migrate=.15),'viscous':dict(irr=False)}
MASS=np.arange(60,141)*.01
OFFSET=np.arange(-750,751)*.002
@lru_cache(None)
def tracks():
    obs=read(D/'luminosities.csv')
    return {mass:(arr(series,'log10_yr')-6,arr(series,'log10_lsun')) for mass,series in
         [(float(key),rows) for key,rows in groups(obs,'mass').items()]}

def logL(m,t):
    bank=tracks();grid=np.array(sorted(bank))
    i=np.clip(np.searchsorted(grid,m),1,len(grid)-1)
    v,u=grid[i-1],grid[i]
    w=np.log(m/v)/np.log(u/v)
    def at(k):
        age,lum=bank[k]
        assert age.min()<=min(t) and max(t)<=age.max(),(m,k,t.min(),t.max(),age.min(),age.max())
        return np.interp(t,age,lum)
    return (1-w)*at(v)+w*at(u)

def radii(m,t,norm):
    lm=np.log10(m)
    rv=np.log10(norm)+(1/3+1.81*4/9)*lm-(2./3)*t
    ri=7./3*np.log10(110./160.)+2./3*logL(m,t)-lm/3
    return rv,ri

def law(m,norm=3.3,irr=True,t1=.5,t2=3.,delay=0.,move=1.,migrate=0.,n=48):
    # CDF on the radius grid. Release is uniform in log age, and log accretion scatter is 0.4 dex.
    x,w=np.polynomial.legendre.leggauss(n)
    lo,hi=np.log10([t1,t2])+delay*np.log10(m)
    time=(hi+lo+(hi-lo)*x)/2
    rv,ri=radii(m,time,norm)
    r=(OFFSET+np.log10(2.7*m/move))[:,None]
    if irr:
        rem=-np.expm1(np.log(10.)*(12./7)*(ri-r))
        with np.errstate(divide='ignore'):
            r=r+(2./9)*np.log10(np.maximum(0.,rem))
    F=np.sum(ndtr((r-rv)/(.4*4/9))*w[None,:],axis=1)/2
    b=np.maximum(np.gradient(F),0.)
    assert abs(1-b.sum())<2.e-6
    b/=b.sum()
    kernel=lambda w:np.exp(-.5*(OFFSET/w)**2)
    if migrate:
        ker=kernel(migrate);b=fftconvolve(b,ker/ker.sum(),mode='same')
        b=np.maximum(b,0.);b/=b.sum()
    y=fftconvolve(b,kernel(WIDTH),mode='same')
    mu=OFFSET@b
    sig=np.sqrt((OFFSET-mu)**2@b)
    wtot=np.hypot(sig,WIDTH)
    gaussian=(WIDTH/wtot)*np.exp(-.5*((OFFSET-mu)/wtot)**2)
    return np.stack([np.clip(y,0,1),gaussian]),b

def prepare():
    out={};rows=[]
    for name,cfg in MODELS.items():
        block=[]
        for m in MASS:
            a,b=law(m,**cfg)
            block.append(a)
            x=2.7*m*10**OFFSET
            q=qtile(x,b)
            if round(100*m)%10==0:
                rows.append(dict(model=name,msun=m,r16=q[0],r50=q[1],r84=q[2],
                 max_contrast=np.max(a[0]),density_mode=x[np.argmax(a[0])],peak_smooth=np.max(a[1])))
        out[name]=np.asarray(block,dtype=np.float32)
        print('disk grid',name,flush=True)
    np.savez_compressed(R/'disk_curves.npz',**out)
    save(R/'disk_summary.csv',rows)
    # Track medians at fixed accretion, with both sources of heating.
    rows=[]
    for m in MASS[::10]:
        age=np.array([.5,.75,1.,1.5,2.,2.5,3.,4.,5.])
        rv,ri=radii(m,np.log10(age),3.3)
        v,h=10.**rv,10.**ri
        def solve(v,h):
            lo=np.maximum(v,h);hi=lo*2
            for _ in range(45):
                mid=.5*(lo+hi)
                hot=(v/mid)**4.5+(h/mid)**(12/7)>1
                lo,hi=np.where(hot,mid,lo),np.where(hot,hi,mid)
            return .5*(lo+hi)
        for j,t in enumerate(age):
            rows.append(dict(msun=m,time_myr=t,nominal=2.7*m,rvisc=v[j],rirr=h[j],
                             small=solve(v,h)[j],grown=solve(v*1.6/3.3,h)[j]))
    save(R/'tracks.csv',rows)
@lru_cache(None)
def curves():return load(R/'disk_curves.npz')
def profile(model,m,a,p,width=WIDTH):
    """Return the mean fractional response for a factor-two excess at each disk's own front."""
    lm=np.log10(m)
    x=np.log10(a)
    if model in ['period','p1400']:delta=(2./3)*np.log10(p/1400.)
    elif model=='fixed':delta=x-np.log10(2.7)-lm
    elif model=='radius':delta=x-np.log10(2.45)
    elif model.startswith('law_'):
        _,r,s=model.split('_')
        delta=x-np.log10(float(r))-float(s)*lm
    else:
        tab=curves()[model.split('+')[0]]
        ix=np.clip(m*100-60,0.,80.)
        y=np.clip((x-np.log10(2.7)-lm)*500+750,0.,1500.)
        return map_coordinates(tab[:,int(model.endswith('+gaussian'))],np.broadcast_arrays(ix,y),
                               order=1,mode='nearest',prefilter=False).astype(float)
    return np.exp(-.5*(delta/width)**2)
if __name__=='__main__':prepare()
