"""Do individual absorption lines support apparent shifts of the host star?

Use the epoch fluxes directly, separately from the velocities fitted to them
by DPAC. All likelihoods for line shifts are relative to a flat spectrum with
the same continuum nuisance terms projected out. The velocity prior and
broadening grid are shared by all time models. Only compare models within
a given mask, template, noise recipe and set of visits.
"""
from select_list import *
import numpy as np,sys,os,itertools
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr,logsumexp
from scipy.stats import norm
from scipy.signal import fftconvolve
from functools import lru_cache
F=P/'rvs_control'
OUT=F/'diagnostic'
CACHE=S/'outputs'/'rvs'
C=299792.458
W=846.+.025*np.arange(961)
CA=np.array([850.035,854.444,866.452])
dist=np.min(abs(W[:,None]-CA[None]),axis=1)
def mad(x):
    return 1.4826*np.nanmedian(abs(x-np.nanmedian(x)))
def data(key,sel='clean'):
    source=f'{key}_epochs.csv'if key in ('w23','w30','w33')else 'epochs.csv'
    R=[r for r in rd(F/source)if r['key']==key]
    a=np.array([(r['keep']=='1'if sel=='clean'else r['good']=='1')for r in R])
    with np.load(F/f'{key}.npz')as q:
        assert [int(r['tid'])for r in R]==list(q['id'])
        y,e,m=(q[k][a].copy()for k in ['y','e','mask'])
    return [r for r,k in zip(R,a)if k],y.astype(float),e.astype(float),m
def broaden(y,vsini,eps=.6):
    if vsini<=0:return y.copy()
    # Integrate the projected rotation kernel across each velocity pixel,
    # including for values below the nominal width of a resolution element.
    v=C*.025/858.
    z=np.arange(-int(np.ceil(vsini/v))-1,int(np.ceil(vsini/v))+2)
    u=(z[:,None]+(np.arange(65)+.5)/65-.5)*v/vsini
    s=np.maximum(0.,1.-u*u)
    a=(2*(1-eps)*np.sqrt(s)+.5*np.pi*eps*s).sum(1)
    return np.convolve(y-1.,a/a.sum(),mode='same')+1.
@lru_cache(32)
def signal(tag,h):
    with np.load(F/'library.npz')as q:y=q[tag]
    z=broaden(y,h)
    return CubicSpline(W,z-1.)
def template(tag,h,v):
    return signal(tag,h)(W[None,:]/(1.+np.asarray(v)[:,None]/C))
def prep(y,e,m):
    # Local noise from the metal-line region, ignoring the broad triplet
    # wings. Adjacent pixel correlations include any remaining weak lines.
    out=[]
    for z,v,I in zip(y,e,m):
        p=I&(dist>.91)
        pv=np.polynomial.legendre.legvander((W-858.)/12.,5)
        raw=z-pv@np.linalg.lstsq(pv[p],z[p],rcond=None)[0]
        base=np.median(v[I])
        scale=mad(raw[p]);d=np.clip(raw,-3.5*base,3.5*base)
        def rho(lag):
            ix=p[lag:]&p[:-lag]
            return np.corrcoef(d[lag:][ix],d[:-lag][ix])[0,1]
        out.append([base,scale,rho(1),rho(2),rho(3)])
    return np.array(out)
def pieces(part):
    if part=='all':return [np.ones(len(W),bool)]
    if part=='metal':return [dist>.91]
    if part=='core':return [dist<.62]
    if part=='shell':return [(dist>.15)&(dist<.91)]
    if part=='skip':return [dist>.15]
    if part=='far':return [dist>1.08]
    if part=='split':return [dist<.74,dist>=.74]
    if part.startswith('ca'):return [abs(W-CA[int(part[-1])])<.76]
    if part in ['blue','mid','red']:
        return [(dist>.91)&(np.floor((W-846.)/8.)==['blue','mid','red'].index(part))]
    raise KeyError(part)
def noise(weights,X):
    base,raw,one,two,three=X.T
    # Fixed common lag-one correlation. For bright stars this estimate
    # is deliberately conservative because residual lines inflate it.
    rho=np.clip(np.median(one),0.,.62)
    sig=np.minimum(1.3*base,np.maximum(base,raw))
    if weights=='diag':return base,0.
    if weights=='safe':return 1.15*sig,min(rho+.12,.66)
    if weights=='est':return raw,rho
    assert weights=='main'
    return sig,rho
def design(z,I,s,rho,part,add=None):
    # A separate low-order line-free continuum per exposure. Include
    # arbitrary nuisance columns when subtracting local emission patterns.
    rr=np.r_[0.,rho*(np.diff(np.where(I)[0])==1)]
    def wh(a):
        return (a[... ,I]-rr*np.roll(a[...,I],1,axis=-1))/(s*np.sqrt(1.-rr*rr))
    H=np.polynomial.legendre.legvander((W-858.)/12.,2 if part.startswith('ca')or part in ['red','blue','mid']else 4).T
    if add is not None:H=np.vstack([H,add])
    q=np.linalg.qr(wh(H).T)[0]
    x=wh(z)
    a=x-q@(q.T@x)
    def product(M):
        V=wh(M)
        proj=V@q
        return V@a,np.maximum(0.,np.einsum('ij,ij->i',V,V)-np.einsum('ij,ij->i',proj,proj))
    return a,product
def margin(b,a,mu=1.,width=.55):
    # Integrate a positive line-depth factor under a normalized truncated
    # Gaussian. Permit an independent depth for each epoch and each region.
    r=1./width**2;B=b+r*mu;A=a+r
    return .5*B*B/A-.5*r*mu*mu-.5*np.log(A/r)+log_ndtr(B/np.sqrt(A))-log_ndtr(mu/width)
def grid(key):
    if key in ['w34','w16','w02']:return np.arange(-180.,180.1,1.)
    return np.arange(-88.,104.01,.25)
def hgrid(key):
    if key in ['w34','w16']:return [0.,8.,16.,26.,40.,60.,85.,115.,150.,195.]
    return [0.,6.,12.,18.,26.,36.,50.]
def per_visit(key,ref,part,weights='main',sel='clean',h0=None):
    R,y,e,m=data(key,sel)
    X=prep(y,e,m);s,rho=noise(weights,X)
    v=grid(key);hg=hgrid(key)if h0 is None else h0
    L=np.zeros((len(hg),len(R),len(v)))
    for S0 in pieces(part):
        # Group exact same masks. Since the pixel errors and correlation
        # are constant within a visit we can share the projected basis.
        groups={}
        for j,p in enumerate(m&S0[None,:]):
            groups.setdefault(p.tobytes(),[]).append(j)
        for g in groups.values():
            z=np.array(g);I=m[g[0]]&S0
            wh=np.r_[0.,rho*(np.diff(np.where(I)[0])==1)]
            def white(a):
                return (a[...,I]-wh*np.roll(a[...,I],1,axis=-1))/np.sqrt(1.-wh*wh)
            H=np.polynomial.legendre.legvander((W-858.)/12.,2 if part.startswith('ca')or part in ['red','blue','mid']else 4).T
            Q=np.linalg.qr(white(H).T)[0]
            Y=white(y[z]);Y=Y-(Y@Q)@Q.T
            for k,h in enumerate(hg):
                M=white(template(ref,h,v))
                U=M-(M@Q)@Q.T
                b=Y@U.T
                a=np.einsum('ij,ij->i',U,U)
                L[k,z]+=margin(b/s[z,None]**2,a[None]/s[z,None]**2)
    return v,np.array(hg),L,R,X,s,rho
def qnum(v,y):
    w=np.exp(y-logsumexp(y));q=np.interp([.05,.16,.5,.84,.95],w.cumsum()-.5*w,v)
    return dict(zip('v05 v16 v50 v84 v95'.split(),q),peak=v[np.argmax(y)])
def joint(v,hg,L,R):
    # Finite uniform grid for a common velocity or independent velocities.
    # All widths share equal weight. Jitter dispersions use a Gaussian
    # convolution restricted and renormalized to this same velocity grid.
    H=len(hg);V=len(v)
    one=logsumexp(L.sum(1),axis=0)-np.log(H)
    zero=logsumexp(one)-np.log(V)
    diffuse=logsumexp((logsumexp(L,axis=2)-np.log(V)).sum(1))-np.log(H)
    vcut=abs(v)<=75.
    J=[]
    for jitter in [0.,1.,2.,4.,8.,16.,32.,64.,128.]:
        if jitter==0:mat=L[:,:,vcut]
        else:
            # Evaluate normalized positive sums. Large dynamic range in
            # bright control stars requires direct summation in log space.
            z=-.5*((v[None,:]-v[vcut,None])/jitter)**2
            z-=logsumexp(z,axis=1)[:,None]
            b=L.max(axis=-1,keepdims=True)
            approx=np.exp(L-b)@np.exp(z).T
            mat=np.log(np.maximum(approx,1.e-300))+b
            # Evaluate extreme tails exactly in log space.
            h,i,j=np.where(approx<1.e-270)
            for k in range(0,len(h),1024):
                ix=slice(k,k+1024)
                mat[h[ix],i[ix],j[ix]]=logsumexp(L[h[ix],i[ix]]+z[j[ix]],axis=1)
        J.append(logsumexp(mat.sum(1))-np.log(H*vcut.sum()))
    vpub=np.array([float(r['v'])for r in R])
    assert np.min(vpub)>v.min() and np.max(vpub)<v.max()
    ix=np.argmin(abs(v[None]-vpub[:,None]),axis=1)
    pred=logsumexp(L[:,np.arange(len(R)),ix].sum(1))-np.log(H)
    z=np.array(J)-J[0]
    pk,iv=np.unravel_index(np.argmax(L.sum(1)),(H,V))
    line=logsumexp(L.sum(1),axis=1)-np.log(V)
    widths=np.exp(line-logsumexp(line))
    stats=dict(n=len(R),log0=zero,spread=diffuse-zero,vary=logsumexp(J[1:])-np.log(8.)-J[0],pipe_minus_mode=pred-max(one),
        hmax=hg[pk],hmean=widths@hg,**qnum(v,one))
    for a,b in zip([0,1,2,4,8,16,32,64,128],z):stats['s'+str(a)]=b
    for nm,vel in [('dahm',-6.91),('comb',-35.871788)]:
        stats[nm]=np.interp(vel,v,one)-max(one)
    # A leave-one-out score for each visit. Learn only the width from
    # the other visits, integrating their unknown common velocity out.
    rows=[]
    for i,r in enumerate(R):
        weights=logsumexp(L.sum(1)-L[:,i],axis=1)
        weights-=logsumexp(weights)
        like=logsumexp(weights[:,None]+L[:,i],axis=0)
        a=logsumexp(L.sum(1)-L[:,i])-np.log(V*H)
        pred0=zero-a;pred1=logsumexp(like)-np.log(V)
        rows.append(dict(idx=i,tid=r['tid'],time=r['BJD_TDB'],v=r['v'],err=r['err'],out=r['out'],
               loo0=pred0,loo1=pred1,looDiff=pred0-pred1,dp=(like[ix[i]]-like.max()),lnmode=like.max(),**qnum(v,like)))
    return stats,rows
def run(key,ref,part,weights='main',sel='clean'):
    assert key!=ref
    v,hg,L,R,X,s,rho=per_visit(key,ref,part,weights,sel)
    q,rows=joint(v,hg,L,R);label=f'{key}_{ref}_{part}_{weights}_{sel}'
    tags=dict(key=key,ref=ref,mask=part,weight=weights,filt=sel)
    r=dict(**tags,**q,rho=rho,ratio=np.median(s/X[:,0]),r1=np.median(X[:,2]),r2=np.median(X[:,3]),r3=np.median(X[:,4]))
    print(label,*(round(r[k],3)for k in ['v50','v05','v95','log0','spread','vary','hmax','rho','pipe_minus_mode']),flush=True)
    OUT.mkdir(parents=True,exist_ok=True);CACHE.mkdir(parents=True,exist_ok=True)
    save(OUT/('summary_'+label+'.csv'),[r])
    save(OUT/('single_'+label+'.csv'),[dict(**tags,**a)for a in rows])
    np.savez_compressed(CACHE/(label+'.npz'),v=v,h=hg,L=L,time=np.array([float(r['BJD_TDB'])for r in R]),id=np.array([int(r['tid'])for r in R]))
if __name__=='__main__':
    cases=[v.split(':')for v in sys.argv[1].split(',')]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    for x in cases[i::int(sys.argv[2])]:run(*x)
