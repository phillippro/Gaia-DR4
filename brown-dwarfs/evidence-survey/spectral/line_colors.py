"""Measure relative shifts between different lines of CD-35 2722 B.
No orbital ephemeris, periodogram or time-variable stellar priors here.
Use the *same* empirical Doppler derivative for all lines. Two external
templates supply continuous labels rather than fitted radial velocities.
"""
import sys,hashlib
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from synthetic import tpl,VREF,C
import profile_merge as pm
from profile_segments import H,D,F,bg,eligible,pixels,operator,solve,profile_block,directions
OUT=H/'colors'
KEYS=['common','temperature','strength','wavelength','intensity','even','odd']
# Five alternative assignments to line properties. The 67 km/s offsets
# mis-register the masks only. Never change the Doppler or shape template.
MODES={'base':(7.,0.),'broad':(14.,0.),'narrow':(3.5,0.),
       'plus':(7.,67.),'minus':(7.,-67.)}
def register(y,origin):
    x=y['Xstar']
    i,b,_=operator(x,y['step'],len(y['spectrum']))
    f=np.einsum('ij,ij->i',b,y['spectrum'][i])
    u=x+origin-y['shiftgrid']-VREF;w=y['weights'].copy();w/=w.sum()
    f=f-w@f;f/=np.sqrt(w@(f*f))
    s=tpl(1800)
    def loss(v):
        g=s(u-v);g-=w@g
        return -(w*f)@g/np.sqrt(w@(g*g))
    a=np.arange(-15.,15.1,.5)
    best=a[np.argmin([loss(k) for k in a])]
    z=minimize_scalar(loss,bounds=(best-.5,best+.5),method='bounded')
    return float(z.x),-float(z.fun)
def make_labels(u,v,mode):
    width,dv=MODES[mode];dt=.4
    grid=np.arange(u.min()-100.,u.max()+102.,dt)
    x=grid-VREF-v-dv
    a,b,c=[tpl(k) for k in [1700,1800,1900]]
    smooth=lambda f:gaussian_filter1d(f,width/dt)
    hot=smooth(c(x,1)**2);cold=smooth(a(x,1)**2)
    scale=smooth(b(x,1)**2)
    power=hot+cold
    # Temperature is high where lines become steeper as the model warms.
    contrast=(hot-cold)/(power+.15*np.mean(power))
    depth=.5*np.log(scale+.15*np.mean(scale))
    z=(grid>=min(u))&(grid<=max(u))
    w=b(x,1)**2*z;w/=w.sum()
    def norm(y):
        m=w@y;r=np.sqrt(w@((y-m)**2))
        return (y-m)/r,m,r
    U,m1,s1=norm(contrast);V,m2,s2=norm(depth)
    # Intensity coefficient = 10% of the full hot minus cool contrast.
    data=np.c_[U,V,(np.exp(grid/C)-1620.)/100.,.10*(c(x)-a(x))]
    assert np.isfinite(data).all()
    return CubicSpline(grid,data,axis=0,extrapolate=False),dict(thermal_m=m1,thermal_sd=s1,
                 depth_m=m2,depth_sd=s2,correlation=w@(U*V),offset=dv,width=width)
def classes(origin,v,u,mode,step=5.):
    labels,meta=make_labels(u,v,mode)
    def matrix(model,t,j):
        x=t+origin-model['shiftgrid'];T,S,L,I=labels(x).T
        y=directions(model,t,j);d=y[:,0]
        col={5.:[5,6],3.5:[3,4]}[step]
        return np.column_stack((d,d*T,d*S,d*L,model['amp'][j]*I,y[:,col]))
    return matrix,meta
def raw(h):
    path=F/f'pixels_{h:02d}.npz'
    manifest=next(r for r in bg.read(D/'basis_manifest.csv') if int(r['h'])==h)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest['sha']
    g,origin=pixels(h,.90,return_origin=True)
    assert abs(np.median(g[2][:,1]+origin)/C-np.log(float(manifest['wl'])))<.004
    meta,y=solve(g,training='profiles')
    u=y['Xstar']+origin-y['shiftgrid']
    # Verify conversion to the original barycentric log wavelength.
    assert np.max(abs(g[2][:,1]+origin-y['v'][y['idx']]-u))<1.e-8
    ref=[r for r in bg.read(F/f'rv_prod_{h:02d}.csv') if r['label']=='joint']
    np.testing.assert_array_equal(y['ix'],bg.col(ref,'ix'))
    np.testing.assert_allclose(y['v'],bg.col(ref,'shift'),rtol=0.,atol=.00001)
    return g,origin,meta,y,u
def reduce(h,folder=OUT,modes=tuple(MODES)):
    folder.mkdir(exist_ok=True,parents=True)
    g,origin,meta,y,u=raw(h)
    v,corr=register(y,origin)
    fine=solve(g,1.45,.013,True)
    stats=[]
    for mode in modes:
        fn,extra=classes(origin,v,u,mode)
        r,s=profile_block(h,g,meta,y,True,fine,basis=fn,keys=KEYS)
        # Per-segment relative shifts for the wavelength slope are only
        # identified over the narrow width of the segment. Pool for inference.
        assert np.isfinite(r['info']).all() and s['min_signal']>-1.e-9
        np.savez_compressed(folder/f'{mode}_{h:02d}.npz',**r)
        stats.append(dict(mode=mode,**s,registration=v,r=corr,wavelength=np.exp(np.mean(u)/C),**extra))
        print(h,mode,round(v,4),round(corr,4),s['min_signal'],flush=True)
    bg.save(folder/f'check_{h:02d}.csv',stats)
def pool(mode,omit=(),cal=.55,folder=OUT):
    data=[]
    for h in eligible():
        if h in omit:continue
        with np.load(folder/f'{mode}_{h:02d}.npz') as z:data.append((h,dict(z)))
    return pm.combine_segments(data,cal=cal,keys=KEYS)
if __name__=='__main__':reduce(eligible()[int(sys.argv[1])])

