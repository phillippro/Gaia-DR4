"""Control comparisons on the extracted H1567 traces. No velocity is put into
the physical fits. Scores and off-window dispersions are descriptive only.
Cross-correlate full wavelength segments on a log-wavelength grid. The same
estimator is applied to the other fibres. The separate bright-dwarf control
tests the template wavelength frame independently of the faint science data.
"""
import sys,csv
from calibrate import *
from scipy.signal import correlate
step=.75;ng=480;vel=step*np.arange(-ng,ng+1)
def broad(f,dx,vsini):
    y=gaussian_filter1d(f,1.12/dx)
    if vsini>0:
        t=dx*np.arange(-int(vsini/dx),int(vsini/dx)+1)/vsini
        u=1.-t*t
        a=1.2*np.sqrt(np.maximum(u,0.))+.2*np.pi*u
        y=np.convolve(y,a/a.sum(),'same')
    return y-gaussian_filter1d(y,29./dx)
def objects(a):
    for key,spin in [('bt1600',10.),('bt1300',10.),('bt1800',10.),('bt1600',4.),('bt1600',22.),('bt1800',22.)]:
        x,y=a[key]
        yield key,spin,(x,broad(y,np.median(np.diff(x)),spin))
def clip(y,g):
    if not np.any(g):return g
    q=np.median(abs(y[g]-np.median(y[g])))*1.4826
    return g&(abs(y)<max(5.5*q,3.))
def control(a):
    data=[]
    for x,y,w in a['empirical']:
        ok=w>max(np.median(w)*.2,30)
        y=y-smooth(y,43.)
        data.append((x,y,np.minimum(1.,w/max(np.median(w),1.))*ok))
    return data
def measurements(tag,limit=.90,monitor=None,extra=None):
    with np.load(D/(tag+'.npz')) as z:
        science=z['science'].astype(float);dy=z['fiber']
    meta=[q for q in csv.DictReader(open(D/(tag+'_info.csv'))) if q['role']=='offset']
    key='sepB' if tag=='sepC' else tag
    cached={}
    assert len(meta)==len(science)
    # Exclude weakly calibrated segments (including any bad coarse matches).
    for it,(info,feed) in enumerate(zip(meta,science)):
        which=info.get('cal_key',key)
        if which not in cached:
            with np.load(D/(which+'_cal.npz')) as z:scale=z['data']
            cal=list(csv.DictReader(open(D/(which+'_cal.csv'))))
            use=np.array([float(q['r'])>.26 and abs(float(q['shift']))<10 and float(q['nominal_se'])<.4 for q in cal])
            cached[which]=(scale,use)
        scale,use=cached[which]
        v=float(info['berv_km_s'])
        samples=[]
        for j,(xx,atm,good,star) in enumerate(scale):
            u=feed[:,j];y,e,g=u.transpose(1,0,2)
            if extra is not None:
                y=y.copy()
                y[0]+=extra.get((it,j),0.)
            k=(g>0)&(good>0)&(atm>limit)&(star>.4)&(star<1.5)&(abs(np.gradient(atm))<.07)
            # Never use companion lines to learn the on-star spectral pattern.
            # Project a smooth scaled copy of the directly observed stellar flux.
            valid=k&(abs(y-median_filter(y,(1,5)))<np.maximum(6.*e,.55*abs(y)))
            smoothstar=smooth(star*valid,36.)
            s=smooth(y*valid,36.)/np.maximum(.015,smoothstar)
            sig=np.hypot(e,.025*abs(s));yy=(y-star*s)/sig
            # Approximate local weight for a wavelength-independent fractional
            # line contribution. Use science continuum for every comparison trace.
            target=np.clip(s[0],np.median(s[0])*.22,max(1.,np.median(s[0])*2.5))
            target=np.maximum(target,1.)*atm
            w=np.zeros_like(yy)
            for f in range(len(y)):
                if use[j] and np.sum(valid[f])>=120:
                    ok=clip(yy[f],valid[f])
                    if ok.sum()<120:continue
                    noise=np.maximum(.70,1.4826*np.median(abs(yy[f,ok]-np.median(yy[f,ok]))))
                    # Remove terrestrial-line gradients, smooth color and stellar derivative.
                    c=np.linspace(-1.,1.,len(xx))
                    A=np.stack([np.ones_like(c),c,c*c,star-1.,np.gradient(star),atm-1.,np.gradient(atm)],axis=1)
                    yy[f]-=A@np.linalg.lstsq(A[ok],yy[f,ok],rcond=1.e-9)[0]
                    w[f]=ok*(target/(sig[f]*noise))**2
                    if monitor is not None and f==0:
                        monitor(it,j,xx+C*np.log1p(v/C),valid[0],ok,w[0],A,smoothstar[0],star,target,sig[0])
            samples.append((xx+C*np.log1p(v/C),yy*sig/target,w))
        yield info,dy,samples
def gridify(s):
    rows=[]
    for x,v,w in s:
        v=np.atleast_2d(v);w=np.atleast_2d(w)
        # Work in pixel space, with fractional binning only of sufficient statistics.
        left=x[0]-step*ng;b=(x-left)/step;j=b.astype(int);q=b-j
        n=j[-1]+ng+2
        def spread(y):
            return np.stack([np.bincount(j,a*(1.-q),minlength=n)+np.bincount(j+1,a*q,minlength=n) for a in y])
        rows.append((left+step*np.arange(n),spread(w*v),spread(w)))
    return rows
def curves(mat,obj):
    xx,yy=obj;out=[]
    for grid,wy,w in mat:
        shape=np.interp(grid,xx,yy)
        def corr(u,v):
            return fftconvolve(u,v[None,::-1],mode='full',axes=1)[:,len(grid)-1-ng:len(grid)+ng]
        G=corr(wy,shape);H=corr(w,shape**2)
        J=corr(w,np.gradient(shape,step)**2)
        out.append(np.stack([G,H,J],axis=1))
    return np.stack(out,axis=1)
def combine(table,range_v=(-45.,45.)):
    c,b,j=table.sum(axis=0);z=c/np.sqrt(np.maximum(b,1.e-10))
    k=np.where((vel>=range_v[0])&(vel<=range_v[1]))[0];ii=k[z[k].argmax()]
    valid=abs(vel)>75.;loc=np.median(z[valid]);s=1.4826*np.median(abs(z[valid]-loc))
    zz=(z-loc)/max(1.e-8,s)
    d=np.hypot(b[ii],0.)
    return dict(peak_v=vel[ii],height=zz[ii],formal=z[ii],off_sd=s,out_peak=zz[valid].max(),all_v=vel[z.argmax()],
                 amp=c[ii]/max(d,1.e-16),amp_error=s/max(1.e-7,np.sqrt(d)),formal_dv_10pct=10./np.sqrt(max(1.e-12,j[ii])),
                 nseg=int((table[:,1,ii]>1.e-12).sum()),contributors=int((table[:,0,ii]>0.).sum())),zz
def analyze(tags):
    a=ref();templates=list(objects(a))
    if tags==['control']:
        r=[];mat=gridify(control(a))
        for label,spin,q in templates:
            y=curves(mat,q)[0]
            s,z=combine(y,(-150.,150.))
            r.append(dict(key=label,spin=spin,**s))
            print(label,spin,s['peak_v'],s['height'],s['all_v'],flush=True)
        save('control.csv',r)
        return
    for tag in tags:
        r=[];bydet=[];subset=[];cc={}
        for cutoff in [.90,.97]:
            Q=[gridify(s) for meta,dy,s in measurements(tag,cutoff)]
            for lab,spin,q in templates:
                y=np.array([curves(m,q) for m in Q])
                for i in range(y.shape[1]):
                    spec=y[:,i].sum(0);s,z=combine(spec)
                    info=dict(tag=tag,key=lab,spin=spin,cut=cutoff,fibre=i,nfile=len(y))
                    r.append(dict(info,**s))
                    if cutoff==.9:cc['%s_%02d_%d'%(lab,spin,i)]=z
                    if i>1:continue
                    for det in range(3):bydet.append(dict(info,detector=det+1,**combine(spec[det::3])[0]))
                    for j in range(len(y)):
                        subset.append(dict(info,index=j,**combine(y[j,i])[0]))
                        if len(y)>1:subset.append(dict(info,index=-1-j,**combine(spec-y[j,i])[0]))
                print(tag,cutoff,lab,spin,' '.join('%.2f/%.2f'%(u['peak_v'],u['height']) for u in r[-y.shape[1]:][:4]),flush=True)
        save(tag+'_peaks.csv',r);save(tag+'_detector.csv',bydet);save(tag+'_splits.csv',subset)
        np.savez_compressed(D/(tag+'_cc.npz'),vel=vel,**cc)
if __name__=='__main__':analyze(sys.argv[1:])

