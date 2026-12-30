"""Line-scale checks unrelated to the B orbital solution.
Evaluate translations on two parts of the same spectra, with calibration
drift affecting both. Use an external BT-Settl template for a check
independent of shift-registered empirical spectra. Also use season-held
empirical spectra. No orbital predictions or time-dependent RV priors.
"""
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d,minimum_filter1d
from scipy.interpolate import CubicSpline
from scipy.linalg import block_diag,helmert
from profile_segments import H,F,D,eligible,bg,solve,pixels,kernels
from held_template import valid,surface
from synthetic import tpl,VREF,C
import sys
def empirical(h,cut,fold):
    q=pixels(h,cut)
    if q is None:return
    dates,se,r=q
    info=bg.read(D/'epochs.csv')
    keep=np.array([int(info[d]['season'])!=fold for d in dates])
    if sum(keep)<8:return
    k=r[:,0].astype(int);digit=keep[k]
    a=r[digit].copy();a[:,0]=np.searchsorted(dates[keep],dates[k[digit]])
    off=15.-min(a[:,1]);a[:,1]+=off
    z=solve((dates[keep],se[keep],a),training=True)
    if not z or z[0]['max_dv']>.01 or z[0]['max_sd']>=2.:return
    t=z[1];b=r[~digit].copy();b[:,1]+=off
    L=t['step']*1.01;U=(len(t['spectrum'])-2.01)*t['step']
    x=np.arange(L,U,.20)
    S=CubicSpline(x,surface(t,x)[2],extrapolate=False)
    for m in np.where(~keep)[0]:
        assert dates[m] not in t['ix']
        a=valid(t,b[b[:,0]==m])
        a[:,1]+=t['shiftgrid']
        a=a[(a[:,1]>x[0]+21.)&(a[:,1]<x[-1]-21.)]
        if len(a)<180:continue
        yield dates[m],se[m],S,a,fold
def bt(h,cut,temp):
    z=np.load(F/f'pixels_{h:02d}.npz');S=tpl(temp)
    X=z['x'].astype(float)+C*np.log(z['wl'])+C*np.log1p(z['berv']/C)[:,None]
    for m,(d,se) in enumerate(zip(z['ix'],z['se'])):
        y,e,good,t,sl=z['data'][m].astype(float)
        has=(good>0)&(t>cut)&(np.abs(sl)<.07)&(e>0)&(y>0)&(y<2.5)
        if sum(has)<200:continue
        f=y/t-1.;w=1./((e/t)**2+(.012+.22*abs(1.-t))**2+.036**2)
        x=X[m]-VREF
        a=np.column_stack([x*0.,x,f,w,2.*(x-np.mean(x))/np.ptp(x),1.-t,sl])
        yield d,se,S,a[has],0
def model(s,pixel):
    _,x,y,w,r,t,l=pixel.T
    M=np.cos(np.pi*(r[:,None]+1.)*.5*np.arange(18))
    B=np.column_stack([M,t,l])
    # Rigid registration only sets expansion point. It has no effect on
    # the decision about how many velocity components are estimable.
    off=0.;amp=.8;iv=w
    for it in range(24):
        v=x-off;f=s(v);dv=-s(v,1)
        X=np.column_stack([B,f,dv*amp])
        K=X.T*iv
        A=K@X
        if np.linalg.cond(A)>1.e9:return
        V=np.linalg.inv(A);g=V@(K@y)
        if g[-2]<.1 or g[-2]>2.75:return
        res=y-X@g
        var=V[-1,-1];iv=w/(1.+w*res**2/16.)
        if abs(g[-1])<.00025 and it>=4:break
        if abs(off)>5:return
        off+=np.clip(g[-1],-1.,1.);amp=g[-2]
    if it>20 or var>4. or abs(off)>4.8:return
    q=V[-1]@K;sc=max(1.,(iv@res**2)/(len(res)-len(g)))
    return v,f,amp*dv,off,X[:,:-1],iv,res,q,var,amp,sc
def parts(s,z):
    v,f,d,u,X,iv,res,q,var,amp,sc=z
    step=.25
    x0=max(v.min()-40.,s.x[0]);x1=min(v.max()+40.,s.x[-1])
    x=np.arange(x0,x1,step);F=s(x)
    # Orthogonalize with the same true derivative for all variants.
    bulk=amp*(s(v-.25)-s(v+.25))/.5
    diff=lambda d:amp*(s(v-d)-s(v+d))/(2.*d)
    def new(name,soft,nuisance,odd):
        # Estimate translation for each scale. The two directions together
        # must be exactly the original Doppler derivative.
        J=np.column_stack([X,nuisance])
        W=J.T*iv;B=np.column_stack([soft,d-soft])
        L=B-J@np.linalg.solve(W@J,W@B)
        A=L.T*iv
        if np.linalg.cond(A@L)>1.e9:return
        C=np.linalg.inv(A@L)
        if max(C.diagonal())>100.:return
        F=C@A;err=max(abs(F@d-1.0))
        assert err<.00001
        slope=F@bulk;bias=F@odd
        b=u+F@res
        return dict(key=name,v1=b[0],v2=b[1],c11=sc*C[0,0],c22=sc*C[1,1],c12=sc*C[0,1],
              gain1=slope[0],gain2=slope[1],odd1=bias[0],odd2=bias[1],
              gain0=q@bulk,odd0=q@odd,numerical=err)
    even,od=kernels(lambda t:amp*s(v+t),5.)
    # Split velocities by the excursion of the derivative under a Gaussian
    # smoothing. Limiting case of a low-pass and its high-pass complement.
    for k in (3.,5.,8.):
        lo=gaussian_filter1d(-amp*s(x,1),k/step,mode='nearest')
        yield new('smooth%d'%k,np.interp(v,x,lo),even,od)
    # A second decomposition differentiates narrow from broad Fourier
    # structure. Pad by reflection before the fast transform.
    f0=-amp*s(x,1)
    fft=np.fft.rfft(np.r_[f0,f0[::-1]])
    freq=np.fft.rfftfreq(len(f0)*2,step)
    for lim in (.035,.05,.065):
        filt=.5*(1.-np.tanh((freq-lim)/.003))
        lo=np.fft.irfft(fft*filt)[:len(f0)]
        yield new('fourier%03d'%round(lim*1000),np.interp(v,x,lo),even,od)
    # Classify pixels by distance from a local absorption minimum. Use
    # the trained/model spectrum only. The first velocity is in the core.
    g=gaussian_filter1d(F,1.4/step)
    peaks=find_peaks(-g,prominence=.022,distance=round(7./step))[0]
    center=x[peaks];loc=np.searchsorted(center,v)
    if len(center)>5:
        dist=np.minimum(abs(v-center[np.clip(loc-1,0,len(center)-1)]),abs(v-center[np.minimum(loc,len(center)-1)]))
        for w in [4.,6.,8.]:
            yield new('core%d'%w,d*(dist<w),even,od)
        yield new('deep',d*(f<-.03),even,od)
def worker(h,mode):
    data=[];stats=[]
    for test,cut in [('model',.9),('held',.9),('model',.97),('held',.97),('1700',.9),('1900',.9)]:
        good=0;total=0
        if test=='held':
            obj=(s for i in [1,2,3] for s in empirical(h,cut,i))
        else:obj=bt(h,cut,1800 if test=='model' else int(test))
        for ix,se,S,obs,fold in obj:
            total+=1
            z=model(S,obs)
            if not z:continue
            v,f,d,off,X,iv,res,q,var,amp,sc=z
            good+=1
            for t in parts(S,z):
                if not t:continue
                data.append(dict(h=h,ix=ix,se=se,fold=fold,template=test,cut=cut,v0=off,
                         c00=var*sc,amp=amp,resid_scale=sc,npix=len(v),**t))
        stats.append(dict(h=h,template=test,cut=cut,available=total,passed=good))
        print(stats[-1],flush=True)
        if mode=='check' and test=='held':
            print(data[0]);return
    assert data
    bg.save(H/f'widths_{h:02d}.csv',data);bg.save(H/f'limits_{h:02d}.csv',stats)
if __name__=='__main__':
    worker(eligible()[int(sys.argv[1])],sys.argv[2])

