"""Re-measure visit-to-visit RV changes without a model planet or stellar template.
This is a diagnostic for the primary, never an independent set of extra visits.
Run from any directory. Requires the DR17 files documented in spectra/manifest.csv.
"""
import csv,hashlib,itertools
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar
root=Path(__file__).resolve().parent/'j1559'
c=299792.458
def save(f,o):
    with open(root/f,'w',newline='') as t:
        a=csv.DictWriter(t,fieldnames=list(o[0]));a.writeheader();a.writerows(o)
def read():
    with open(root/'catalog.csv') as f:
        assert f.readline().startswith('#Table1')
        obs=sorted(csv.DictReader(f),key=lambda r:float(r['jd']))
    assert len(obs)==len(set(r['mjd'] for r in obs))==6
    receipts=[];data=[]
    for r in obs:
        f=root/'spectra'/r['file']
        with fits.open(f) as h:
            assert abs(float(r['jd'])-h[0].header['JD-MID'])<1e-5
            data.append([np.array(h[j].data,dtype='u2' if j==3 else 'f8')[:,::-1] for j in [1,2,3,4,5,7]])
            receipts.append(dict(visit=r['visit_id'],file=f.name,url=
                'https://data.sdss.org/sas/dr17/apogee/spectro/redux/dr17/visit/apo25m/'+
                '/'.join(r[k] for k in ['field','plate','mjd','file']),
                bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                header_flags=h[0].header['STARFLAG'],table_flags=int(r['starflag'])))
    save('spectra/manifest.csv',receipts)
    return obs,data
def prepare(visit,bc,channel,method):
    fl,se,flags,wl,sky,t=[a[channel] for a in visit]
    high=(method=='strict')
    valid=np.isfinite(fl+se+flags+wl+sky+t)&(wl>14500)&(wl<17500)
    wl,flags,fl,se,sky,t=[np.copy(x[valid]) for x in [wl,flags,fl,se,sky,t]]
    mask=(0x7fff if high else (0x73ff if method!='light' else 0x01ff))
    keep=(se>0)&(flags&mask==0)
    med=np.nanmedian(fl[keep]) if keep.any() else np.nanmedian(fl)
    if method=='sky':
        keep=(flags&0xff==0)
        fl=np.arcsinh(sky/np.nanmedian(sky[sky>0]));med=np.nanmedian(fl);bc=0
    else:
        keep&=(np.abs(sky)<med*(.025 if high else .1))&(se<.06*med)&(fl>.25*med)&(fl<1.4*med)
        keep&=(t>(.975 if high else .89 if method=='light' else .94))&(t<1.08)
    assert (np.diff(wl)>0).all()
    width=22 if method=='narrow' else 53
    smooth=lambda y:gaussian_filter1d(y.astype('f8'),width,mode='nearest')
    w=smooth(keep)
    cont=smooth(np.where(keep,fl,0))/np.maximum(w,.02)
    active=w>.16
    if method!='sky':
        buffer=np.maximum(cont,med*.3)
        y=fl/buffer-1.
        y=np.clip(y,-.65,.17)
    else:
        y=fl-cont
    # Only interpolated samples with valid adjacent pixels contribute.
    if keep.sum()<8:return None
    x=c*np.log(wl/16000.)+bc
    f=CubicSpline(x[keep],y[keep],extrapolate=False)
    return x,f,(active&keep).astype(float)

def offset(a,b,where,sky=False):
    # Constant masks for the full velocity search, after moving to the Solar
    # System frame for stellar lines. Splitting the shift avoids choosing
    # one observed spectrum as the noise-free template.
    if a is None or b is None:return None
    lo=max(a[0][5],b[0][5]);hi=min(a[0][-6],b[0][-6])
    x=np.arange(lo+(hi-lo)*where[0],lo+(hi-lo)*where[1],1.35)
    span=2 if sky else 4
    ok=np.ones(x.size,dtype=bool)
    for ref in a,b:
        for v in np.arange(-span,span+.1,1.):
            ok&=np.interp(x+v,ref[0],ref[2],left=0,right=0)>.999
    x=x[ok];n=len(x)
    if n<95:return None
    def f(d):
        u=a[1](x-.5*d);v=b[1](x+.5*d)
        u=u-np.mean(u);v=v-np.mean(v)
        # Analytic amplitude adjustment around identical normalized line strengths.
        k=np.sqrt((u@u)/(v@v))
        r=u/np.sqrt(k)-v*np.sqrt(k)
        scale=.04 if sky else .009
        return np.sum(2.*scale**2*(np.hypot(1.,r/scale)-1.))
    r=minimize_scalar(f,bounds=(-2*span,2*span),method='bounded',options={'xatol':1e-5})
    assert r.success and np.isfinite(r.fun)
    curve=max(0,(f(r.x+.15)+f(r.x-.15)-2*r.fun)/(.15**2))
    return r.x,curve,n,r.fun

def graph(rows,count=6):
    X=np.eye(count)
    q=np.array([X[r['j']]-X[r['i']] for r in rows])
    v=np.array([r['d_kms'] for r in rows])
    w=np.sqrt([r['hessian'] for r in rows])
    y,res,rank,_=np.linalg.lstsq(q*w[:,None],v*w,rcond=1e-8)
    assert rank==count-1
    return y,np.average((q@y-v)**2,weights=w*w)**.5
def evaluate(obs,data,method,inj=None):
    shifts=np.zeros(6) if inj is None else np.array(inj)
    matches=[]
    for channel in range(3):
        dat=[prepare(raw,float(r['bc'])+d,channel,method) for r,raw,d in zip(obs,data,shifts)]
        for i,j in itertools.combinations(range(len(obs)),2):
            for k in range(4):
                r=offset(dat[i],dat[j],(k/4.,(k+1)/4.),method=='sky')
                if r is None:continue
                matches.append(dict(method=method,i=i,j=j,detector=channel,block=channel*4+k,
                                 d_kms=r[0],hessian=r[1],pixels=r[2],loss=r[3]))
    y,rms=graph(matches)
    # Delete one contiguous wavelength block at a time. Includes the
    # covariance introduced by the arbitrary mean of the six velocities.
    gr=np.array([graph([r for r in matches if r['block']!=k])[0] for k in range(12)])
    cov=np.cov(gr.T)*(len(gr)-1)**2/len(gr)
    return matches,y,rms,cov
def solve():
    obs,dat=read()
    rows=[];pairs=[]
    for method in ['clean','strict','light','narrow','sky','injected']:
        inj=np.array([-1.65,.18,.7,-.6,1.45,-.08]) if method=='injected' else None
        s,y,rms,cov=evaluate(obs,dat,'clean' if inj is not None else method,inj)
        if method=='clean':
            ref=y.copy()
            np.savetxt(root/'rv_cov_kms2.csv',cov,delimiter=',')
            for i,r in enumerate(obs):
                rows.append(dict(jd=float(r['jd']),mjd=int(r['mjd']),file=r['file'],
                       snr=float(r['snr']),bc=float(r['bc']),catalog=float(r['vhelio']),
                       xcorr=float(r['xcorr_vhelio']),starflag=int(r['starflag']),
                       block_se=np.sqrt(cov[i,i])))
        if method=='injected':
            check=y-ref-inj+inj.mean()
            print('differential injection error',check.round(4))
            for r,d in zip(rows,check):r['injection_error']=d
            continue
        pairs.extend(s)
        print(method,len(s),y.round(3),np.sqrt(np.diag(cov)).round(3),round(rms,3))
        for r,d in zip(rows,y):r[method]=d
        if method=='clean':
            for k in range(3):
                sub=graph([r for r in s if r['detector']==k])[0]
                for r,d in zip(rows,sub):r['chip%d'%k]=d
                print('chip',k,sub.round(3))
    save('rv_changes.csv',rows)
    save('rv_blocks.csv',pairs)
if __name__=='__main__':solve()
