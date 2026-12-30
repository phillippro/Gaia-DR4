"""Surface response of the CD-35 B spectra on their actual stellar grid.

Brightness changes are odd in projected rotation speed. Each receding
strip gains exactly what its opposite loses, so disk-integrated continuum
light alone would not rule out this pattern. The labels describe an
instantaneous contrast. No surface map is assumed to survive for 171 d.
Use the entire measured line displacement to choose the resting frame,
without a period, phase, or model for its physical origin.
"""
import line_colors as lc
from profile_segments import operator,profile_block,directions,solve,pixels,eligible,H,D,bg,C
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
import sys,hashlib
import numpy as np
OUT=H/'surface'
EDGES=np.array([0.,.30,.58,.80,1.])
# strip weight parameters are fractional gray brightness or the
# hot-minus-cold covering asymmetry. Thermal +/-1 swaps pure patches.
KEYS=['velocity','even','odd']+[k+str(i) for k in ('gray','thermal')for i in range(len(EDGES)-1)]
RUNS={'emp':(9.58,.60,.060,.90,0.),'hard':(9.58,.60,.025,.90,0.),
      'soft':(9.58,.60,.170,.90,0.),'vs8':(8.,.60,.060,.90,0.),'vs11':(11.,.60,.060,.90,0.),
      'limb0':(9.58,0.,.060,.90,0.),'limb9':(9.58,.90,.060,.90,0.),
      'tight':(9.58,.60,.060,.97,0.),'external':(9.58,.60,0.,.90,0.),
      'offset':(9.58,.60,.060,.90,67.)}
def geometry(v,eps,N=18):
    # Substitute x=sin(theta) so the edge of the disk is smooth.
    p,w=leggauss(N)
    a=np.arcsin(EDGES)
    theta=.5*((a[1:]+a[:-1])[:,None]+np.diff(a)[:,None]*p)
    x=np.sin(theta);z=np.cos(theta)
    b=(2.*(1.-eps)*z+.5*np.pi*eps*z*z)/(np.pi*(1.-eps/3.))
    g=.5*w[None]*np.diff(a)[:,None]*z*b
    assert abs(2.*np.sum(g)-1.)<1.e-12
    second=2.*np.sum(g*x*x)
    assert abs(second-(15.-7.*eps)/(60.-20.*eps))<1.e-12
    return v*x,g
def operators(q,v,eps,N=18):
    x,p=geometry(v,eps,N)
    z=x[:,:,None]*q[None,None,:]
    disk=2.*np.einsum('ab,abc->c',p,np.cos(z))
    strips=-2.j*np.einsum('ab,abc->ac',p,np.sin(z))
    mom=2.*np.sum(x*p,axis=1)
    return disk,strips,mom,p.sum(1)
@lru_cache(3)
def flux(T):
    u=np.load(D/'cifist_h.npz')[str(T)]
    dig=next(m for m in bg.read(D/'svo.csv') if int(m['temperature'])==T)['nm_flux_hash']
    assert hashlib.sha256(np.ascontiguousarray(u,dtype='<f8').tobytes()).hexdigest()==dig
    return CubicSpline(C*np.log(u[:,0]),u[:,1],extrapolate=False)
def design(y,t,j,abs0,config,log=None,ds=.40,add=None):
    vs,eps,reg,cut,offset,registration=config
    # Work on the real segment grid. Taper only outside the data
    # interval. Use a broad running mean for the external line continuum.
    dx=ds;step=y['step'];co=y['spectrum'];nc=len(co)
    x=np.arange(-90.,step*nc+90.,dx)
    a=np.clip(x,step*1.001,step*(nc-2.001))
    ii,f0,_=operator(a,step,nc)
    disk=np.einsum('ij,ij->i',co[ii],f0)
    taper=np.clip((70.-abs(x-a))/62.,0.,1.)
    taper=.5-.5*np.cos(np.pi*taper)
    disk*=taper
    q=2.*np.pi*np.fft.rfftfreq(len(x),dx)
    B,W,mom,p=operators(q,vs,eps)
    window=x+abs0-y['shiftgrid']-lc.VREF-registration
    def local(T,z):
        f=gaussian_filter1d(flux(T)(z),1.25/dx)
        continuum=gaussian_filter1d(f,55./dx)
        assert np.isfinite(continuum).all() and np.min(continuum)>0.
        return f/continuum-1.,continuum
    middle,_=local(1800,window)
    cold,L=local(1700,window-offset);hot,U=local(1900,window-offset)
    use=(x>min(t))&(x<max(t))
    # Continuum weights are band-specific, from the absolute spectra
    # on each segment, after convolution to common resolving power.
    c=np.mean(U[use]);b=np.mean(L[use]);h=(c-b)/(c+b)
    dv=(hot-cold)*(.5*(1.-h*h))
    ft=lambda r:np.fft.rfft(r)
    real=lambda r:np.fft.irfft(r,n=len(x))
    deconv=B/(B*B+(reg if reg else .060)**2*(1.+(q*4.)**4))
    if add is not None:disk=add(disk,x)
    rec=ft(disk)*deconv;reconv=real(rec*B)
    ext=ft(taper*middle);generated=real(ext*B)
    def calibrate(z):
        m=z[use]-np.mean(z[use]);d=disk[use]-np.mean(disk[use])
        a=m@d/(m@m)
        corr=m@d/np.sqrt((m@m)*(d@d))
        return a,corr
    inv,inv_corr=calibrate(reconv);amp,r=calibrate(generated)
    state=inv*rec if reg else amp*ext
    temp=state*h+amp*ft(dv*taper)
    # Receding lines appear at positive x. Positive contrast on
    # those strips gives a positive first velocity moment.
    Z=np.vstack((real(W*state),real(W*temp)))
    F=CubicSpline(x,Z.T,extrapolate=False)
    T=F(t)
    assert np.isfinite(T).all()
    if log is not None:
        # An independent real-space quadrature checks the sign and
        # normalization, including a velocity balanced thermal map.
        u,g=geometry(vs,eps,36)
        loc=CubicSpline(x,np.c_[real(state),real(temp)])
        sel=np.linspace(min(t),max(t),90)
        test=loc(sel[:,None,None]-u)-loc(sel[:,None,None]+u)
        test=np.einsum('zijk,ij->zki',test,g).reshape(len(sel),-1)
        err=np.max(abs(test-F(sel)))
        det=operators(q[::73],vs,eps,42)
        err0=max(np.max(abs(d-e))for d,e in zip((B[::73],W[:,::73],mom,p),det))
        assert err0<1.e-6 and err<.001,(err0,err)
        log.update(contrast=h,inv=inv,inv_r=inv_corr,amp=amp,r=r,
            grid=dx,transfer=err,moment_err=err0,moment=sum(mom),
            model_rms=np.std((inv*reconv-disk)[use]),data_rms=np.std(disk[use]),
            **{'mom'+str(i):a for i,a in enumerate(mom)},**{'weight'+str(i):a for i,a in enumerate(p)})
    m=directions(y,t,j)
    return np.column_stack((m[:,0],m[:,5:7],T*y['amp'][j,None]))
def allowed(label):
    if label!='tight':return eligible()
    return sorted(set(eligible())&{int(r['h']) for f in lc.F.glob('status_prod_*.csv') for r in bg.read(f)
            if r['label']=='tight'and r['accepted']=='True'})
def run(h,labels):
    for cut in sorted(set(RUNS[label][3]for label in labels)):
        if cut>.90 and h not in allowed('tight'):continue
        if cut==.90:g,origin,meta,y,u=lc.raw(h)
        else:
            g,origin=pixels(h,cut,return_origin=True)
            meta,y=solve(g,training='profiles')
        alt=solve(g,1.45,.013,True)
        registration,corr=lc.register(y,origin)
        for label in labels:
            if RUNS[label][3]!=cut:continue
            config=RUNS[label]+(registration,)
            folder=OUT/label;folder.mkdir(exist_ok=True,parents=True)
            log=dict(label=label,registration=registration,correlation=corr,vsini=config[0],limb=config[1],reg=config[2],cut=cut)
            def basis(z,t,j):
                return design(z,t,j,origin,config,log if z is y else None,ds=.4 if z is y else .33)
            z,d=profile_block(h,g,meta,y,True,finer=alt,basis=basis,keys=KEYS)
            assert z['info'].shape[0]==len(KEYS)*(len(z['ix'])-1)
            np.savez_compressed(folder/f'block_{h:02d}.npz',**z)
            row={**log,**d}
            bg.save(folder/f'check_{h:02d}.csv',[row])
            print(label,h,*(round(row[k],5)for k in ['moment','contrast','inv_r','r','transfer','min_signal','score_error']),flush=True)
if __name__=='__main__':
    selection=sys.argv[2].split(',')
    h=eligible()[int(sys.argv[1])];run(h,selection)
