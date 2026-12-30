"""Calibrate nine upgraded NIRSPEC K orders on observed telluric standards.

Do not identify absorption in an M/L atmosphere as stationary telluric lines.
Use a coarse independent scan in each order and on both dispersion senses.
The grid wavelength scale and all plotted pixel velocities are in vacuum.
"""
from select_list import *
import numpy as np, sys,os
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.signal import correlate
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from functools import lru_cache
N=P/'nirspec'
C=299792.458
X=np.arange(2048)
U=(X-1023.5)/1024.
def meta():
    if os.getenv('BD_COMPACT'):return {int(r['i']):r for r in rd(N/'co_meta.csv')}
    return {int(r['i']):r for p in sorted(N.glob('nod[0-9]*.csv'))for r in rd(p)}
def get(i,keys=('flux','var')):
    k=i//2*2
    with np.load(N/f'nod{k:02d}.npz')as z:
        j=list(z['i']).index(i)
        return [z[s][j].astype(float)for s in keys]
@lru_cache(None)
def atm():
    if os.getenv('BD_COMPACT'):
        with np.load(N/'co_ref.npz') as f:
            return C*np.log(f['w']/22000.),f['b'].astype(float),None
    with np.load(N/'atmosphere.npz') as f:
        w=C*np.log(f['wave']/22000.)
        b=f['basis'].astype(float);co=f['coefs'].astype(float)
    return w,b,co
def high(x,s,q=1.):
    if q is None:return x-gaussian_filter1d(x,s,axis=-1)
    return x-gaussian_filter1d(x*q,s,axis=-1)/np.maximum(gaussian_filter1d(q,s,axis=-1),1.e-9)
def broad(i):
    f,v=get(i)
    w,b,coef=atm()
    # Estimate wavelength zero and first derivative. The broad cross-
    # correlation is only an initial value for independent tile fits.
    a=gaussian_filter1d(np.exp(-np.sinh(b[0])),2.4)
    x=high(a,13.,None)
    sol=[]
    V=np.arange(-13000.,13001.,2.5)
    for j in range(9):
        # The known NIRSPEC K format. Check both orientations of y independently.
        order=39-j
        v0=C*np.log(762500./order/22000.)
        ref=np.interp(v0+V,w,x)
        f0=f[j];z0=np.isfinite(f0)
        med=np.nanmedian(f0)
        if med<0.:continue
        f0=np.clip(np.nan_to_num(f0)/med,-.2,2.2)
        g=high(f0,16.,z0.astype(float))
        g=np.where(z0,np.clip(g,-.95,.6),0.)
        scan=[]
        for sense in (1,-1):
            for dv in np.arange(2.3,3.801,.015):
                t=np.arange(-970.,971.,2.5/dv)
                h=np.interp(t+1023.5,X,g[::sense])
                h-=h.mean()
                dot=correlate(ref,h,mode='valid',method='fft')
                r=np.cumsum(np.r_[0.,ref**2]);e=r[len(h):]-r[:-len(h)]
                c=dot/np.sqrt(e*np.sum(h*h)+1.e-15)
                k=np.argmax(c)
                scan.append((c[k],V[k]-t[0]*dv,dv*sense))
        rate,off,dv=max(scan)
        out=dict(i=i,j=j,order=order,v0=v0,offset=off,slope=dv,cc=rate,wm=22000.*np.exp((v0+off)/C))
        sol.append(out)
        print(i,j,order,'%.3f %.2f %.3f %.2f'%(rate,off,dv,out['wm']),flush=True)
    save(N/f'seed_{i}.csv',sol)
if __name__=='__main__' and sys.argv[1]=='seed':
    for i in map(int,sys.argv[2:]):broad(i)
def t_emission():
    w,b,coef=atm()
    # Water-column loadings vary substantially over this grid. The mean
    # is saturated near the blue edge. Use a shallower template for seeding.
    a=gaussian_filter1d(np.exp(-.50*np.maximum(np.sinh(b[0]),0.)),1.65)
    return w,high(a,12.,None)
def pre_h(f0):
    z0=np.isfinite(f0)
    med=np.nanmedian(f0)
    f=np.clip(np.nan_to_num(f0)/max(.01,med),-.2,2.4)
    g=high(f,15.,z0.astype(float))
    g=np.where(z0,np.clip(g,-.95,.5),0.)
    return g
def polyseed(i,anchor):
    f,v=get(i);w,ref=t_emission()
    guesses=rd(N/f'seed_{anchor}.csv')
    base=np.array([float(q['offset'])for q in guesses])
    # Correct obvious false matches by smooth interpolation across orders.
    smooth=np.polyval(np.polyfit([0,2,4,5,6,7,8],base[[0,2,4,5,6,7,8]],2),np.arange(9))
    base=np.where(abs(base-smooth)<180.,base,smooth)
    V=np.arange(-760.,761.,2.5);grid=np.arange(-2650,2651.,2.5);vals=[]
    for j in range(9):
        g=pre_h(f[j])
        t0=float(guesses[j]['v0'])
        x=np.interp(t0+base[j]+np.arange(-3410.,3411.,2.5),w,ref)
        opt=[]
        E=np.cumsum(np.r_[0.,x*x])
        S=np.sqrt(E[len(grid):]-E[:-len(grid)]+1.e-8)
        for a in np.arange(-3.06,-2.689,.01):
            for b in np.arange(-182.,-8.,9.):
                h=np.interp(grid,(U*1024.*a+U*U*b)[::-1],g[::-1])
                h/=np.linalg.norm(h)+1.e-9
                c=correlate(x,h,mode='valid',method='fft')/S
                k=np.argmax(c);opt.append((c[k],V[k]+base[j],a,b))
        peak,c0,c1,c2=max(opt)
        print(i,j,'%.3f %.2f %.3f %.2f'%(peak,c0,c1,c2),flush=True)
        vals.append(dict(i=i,j=j,cc=peak,v0=t0,offset=c0,slope=c1,bend=c2))
    save(N/f'poly_{i}.csv',vals)
if __name__=='__main__'and sys.argv[1]=='poly':
    for i in map(int,sys.argv[2:]):polyseed(i,i)
def tile(i,j,span=165.,slope=-2.885,offset=None,nb=8):
    f,v=get(i)
    w,t=t_emission();v0=C*np.log(762500./(39-j)/22000.)
    s=pre_h(f[j])
    if offset is None:
        z=0 if i in (56,59,63,60) else (-231 if i==64 else -190)
        offset=[772,701,632,570,502,446,398,352,325][j]+z
    y=v0+offset+slope*1024.*U
    x=np.arange(-span,span+1.,1.25)
    out=[]
    for I in np.array_split(np.arange(len(y)),nb):
        a=np.interp((x[:,None]+y[I]).ravel(),w,t).reshape((len(x),-1))
        g=s[I];g=g-g.mean();a-=a.mean(1,keepdims=True)
        dot=(a@g)/(np.linalg.norm(a,axis=1)*np.linalg.norm(g)+1.e-11)
        t0=np.argmax(dot)
        out.append((x[t0],dot[t0]))
    print(i,j,' '.join('%+.0f/%2d'%(s,round(c*100)) for s,c in out),flush=True)
if __name__=='__main__'and sys.argv[1]=='tiles':
    for i in map(int,sys.argv[2:]):
        for j in range(9):tile(i,j)
