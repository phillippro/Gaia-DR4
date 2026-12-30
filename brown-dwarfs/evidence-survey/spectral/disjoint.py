"""Independent Doppler measurements using a template from a *different* observing season.
This step never reads the published radial velocities or any previous stellar fit.
Input is the first, telluric-only calibration in the companion-data workspace.
"""
import csv,os,hashlib
import numpy as np
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
D=Path(__file__).resolve().parent
C=299792.458
def save(name,rows):
    with open(D/name,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for a in rows for k in a)))
        w.writeheader();w.writerows(rows)
def load():
    path=Path(os.environ.get('BD_FIRST_PASS',D.parent.parent/'companion-data'/'scratch'/'calibrated.npy'))
    assert hashlib.sha256(path.read_bytes()).hexdigest()==(D/'upstream.sha256').read_text().split()[0]
    d=list(csv.DictReader(open(D/'crires_headers.csv')))
    # Only instrument and observation metadata are passed on.
    hd=[dict(date=r['date'],bary=float(r['bary_kms']),snr=float(r['pix_snr']),t=float(r['bjd_tdb'])) for r in d]
    cal={(int(r['h']),int(r['source'])):r for r in csv.DictReader(open(D/'crires_telluric.csv'))}
    x=np.load(path,mmap_mode='r')[3:]
    assert x.shape[:3]==(len(d),21,6) and len(d)==23
    return hd,cal,x
def prepare(data,v,trans):
    lam,y,err,good,tr,slope=data
    if lam.min()<=0:return
    x=C*np.log(lam)+C*np.log1p(v/C)
    assert np.all(np.diff(x)>0)
    valid=(good>0)&(tr>trans)&(abs(slope)<.07)&(y>0)&(err>0)&(y<2.5)
    if valid.sum()<200:return
    fv=y/np.maximum(tr,.3)
    noise=np.hypot(err/np.maximum(tr,.3),.01+.22*abs(1-tr))
    iv=valid/np.maximum(noise,.004)**2
    f=lambda y:gaussian_filter1d(y,52)
    a=f(fv*iv)/np.maximum(f(iv),1.e-6)
    w=iv*a*a*((a>.4)&(a<2.))
    q=fv/np.clip(a,.4,2.)-1.
    assert np.isfinite(q+w).all()
    return x,q,w
def template(spectra):
    start=np.median([s[0][0] for s in spectra])-80.
    grid=np.arange(start,start+2450.,.65)
    interp=lambda x,z:np.interp(grid,x,z,left=0.,right=0.)
    y=np.vstack([interp(x,q*w) for x,q,w in spectra])
    w=np.vstack([interp(x,w) for x,q,w in spectra])
    f=y/np.maximum(w,.01)
    for it in range(3):
        m=(f*w).sum(0)/np.maximum(w.sum(0),1.)
        w*=1./(1.+w*(m[None,:]-f)**2/16.)
    g=lambda z:gaussian_filter1d(z,2.35)
    n=g(w.sum(0))
    v=g((w*f).sum(0))/np.maximum(n,1.)
    return grid,CubicSpline(grid,v),n
def measure(u,r,inject=0.):
    grid,S,N=r;x,y,w=u;x=x+inject
    v=0.
    # Joint offset, tilt, depth and velocity, no imposed phase, no per-night RV prior.
    poly=np.column_stack([np.ones(len(x)),(x-np.mean(x))/np.ptp(x)])
    for it in range(7):
        a=x-v;g=np.interp(a,grid,N,left=0.,right=0.)
        p=S(a);der=-S(a,1)
        sel=(g>np.maximum(20.,np.median(N)*.12))&(w>0)
        if sel.sum()<160:return
        z=w/(1.+w/np.maximum(g,.01))*sel
        z/=1.+((y-p)**2*z)/12.
        A=np.column_stack((poly,p,der))
        rhs=A.T*z
        V=np.linalg.inv(rhs@A)
        b=V@(rhs@y)
        if b[2]<.15:return
        dv=np.clip(b[3]/np.clip(b[2],.5,1.5),-1.,1.)
        v+=dv
        if abs(dv)<.0002:break
    return v,np.sqrt(V[3,3])/np.clip(b[2],.65,1.45),b[2],int(sel.sum()),np.sqrt(np.sum(z*(y-A@b)**2)/sel.sum()),dv
def run():
    d,cal,x=load()
    season=np.array([1 if z['t']<2460500 else 2 if z['t']<2460900 else 3 for z in d])
    valid=np.array([q['snr']>=6. for q in d])
    assert [int(((season==j)&valid).sum()) for j in [1,2,3]]==[11,9,2]
    rows=[]
    for h in range(21):
        for cut in [.90,.97,.78]:
            spectra=[prepare(a,z['bary'],cut) for a,z in zip(x[:,h],d)]
            for train in [1,2]:
                use=[u for i,u in enumerate(spectra) if u and season[i]==train and valid[i]]
                if len(use)<5:continue
                model=template(use)
                for i,u in enumerate(spectra):
                    if u is None or season[i]==train:continue
                    result=measure(u,model)
                    if result is None:continue
                    v,e,b,n,r,last=result
                    c=cal[h,i]
                    row=dict(index=i,date=d[i]['date'],season=season[i],template=train,trans=cut,h=h,o=h//3+2,det=h%3+1,
                        n_train=len(use),shift=v,shift_err=e,amp=b,pixels=n,cal_se=float(c['shift_se']),cal_offset=float(c['shift']),
                        cal_water=float(c['scale_water']),snr=float(c['snr']),resid=r,last_dv=last)
                    if cut==.9:
                        left=measure(u,model,-.250);right=measure(u,model,+.250)
                        if left and right:row['response']=(right[0]-left[0])/.5
                    rows.append(row)
        print(h,len(rows),flush=True)
    save('disjoint.csv',rows)
if __name__=='__main__':run()

