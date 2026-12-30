"""Differential shifts with no synthetic stellar lines.

Each exposure has an independent, telluric-calibrated wavelength scale.
The continuum and atmospheric absorber model have already been projected
out. Compare high-pass residual spectra in the rest frame of the barycentre.
The objective is invariant to multiplying either spectrum by a constant.
"""
from kccf import *
DIF=N/'differ';DIF.mkdir(exist_ok=True)
def peak(x,y,den=0):
    k=y.argmax()
    p=y[k]
    z=x[k]
    c=np.nan
    if 0<k<len(y)-1:
        c=(2.*p-y[k+1]-y[k-1])
        d=(y[k+1]-y[k-1])*.5/c
        z+=d*(x[1]-x[0]);p+=.5*d*d*c
        c=c/(x[1]-x[0])**2
    return z,p,c
def pieces(a,b,deltas,bins=10,sigma=3.4):
    # Triangle interpolation variance is retained in the relative weights.
    # Smooth the two empirical spectra equally and profile their amplitudes
    # independently in each order. Deltas are v(March) minus v(November).
    def pre(z):
        q,w=gaussian_filter1d(z,sigma,axis=1)
        s=q/np.maximum(w,1.e-7)
        e,g=gaussian_filter1d(z,85.,axis=1)
        s-=e/np.maximum(g,1.e-7)
        return np.clip(s,-.6,.6),w
    x,u=pre(a);y,v=pre(b)
    n=len(x);L=np.arange(1200,7700)
    J=L[None,:]+deltas[:,None]
    i=np.percentile(u[L],70);j=np.percentile(v[L],70)
    wx=u[L]/max(i,.02);wy=v[J]/max(j,.02)
    r=np.minimum(i*wx[None,:],j*wy)
    weight=(np.minimum(wx[None,:],wy)>.17)*r
    # Prevent a sharp change of overlap fraction from moving a peak.
    den=np.maximum(wx[None,:]+wy,1.e-8)
    weight=wx[None,:]*wy/den*(i*j/max(i+j,1.e-6))
    X=x[L];Y=y[J]
    def su(d):return d.reshape(len(deltas),bins,-1).sum(-1)
    return np.stack([su(weight*X*Y),su(weight*X*X),su(weight*Y*Y),su(weight)],axis=0)
def cc(a):
    p,q,r,t=a
    return p/np.sqrt(np.maximum(q*r,1.e-16))
def compare_both(i,j,dats,mask,z,dv,kname,sig=3.4):
    target=(i==kname)&mask
    data={};sel=[]
    for order in range(9):
        s=target&(j==order)
        A=s&(z=='N');B=s&(z=='M')
        if not A.any()or not B.any():continue
        g=pieces(dats[A].sum(0),dats[B].sum(0),dv,sigma=sig)
        data[order]=g
    return data
def merge(d,keys,block=True):
    return np.concatenate([d[k] for k in keys if k in d],axis=2)
def stat(arr,dv):
    h=arr.sum(2)
    x,r,k=peak(dv,cc(h))
    if not np.isfinite(x) or len(arr[0,0])<=1:return x,r,99.,99.
    a=cc((h[:,:,None]-arr)).T
    parts=np.array([peak(dv,g)[0]for g in a])
    err=np.std(parts)*np.sqrt(len(parts)-1)
    return x,r,err,np.max(np.abs(x-parts))
def check(prefix=''):
    data=np.load(N/(prefix+'bin.npz'))['T'].astype(float)
    rows=rd(N/(prefix+'bins.csv'))
    q=np.array([int(r['i'])for r in rows]);S=np.array([r['name']for r in rows])
    j=np.array([int(r['j'])for r in rows])
    z=np.array([r['setup'][0]for r in rows]);side=np.array([r['setup'][1]for r in rows])
    dv=np.arange(-41,42)
    choices={'base':q>=0,'aplus':side=='A','bplus':side=='B'}
    if not prefix:choices.update(first=(q<16)|((q>=32)&(q<46)),second=(q<8)|((q>=16)&(q<36))|(q>=46))
    summaries=[];series=[]
    for name0 in (['compB']if prefix else['w12A','w12B']):
        for tag,idx in choices.items():
            if name0=='w12A' and tag in ('first','second'):continue
            for sigma in [3.4,2.0,5.5] if tag=='base'else [3.4]:
                a=compare_both(S,j,data,idx,z,dv,name0,sigma)
                if not a:continue
                for lab,numbers in [('full',range(9)),('blue',range(5)),('CO',range(6,9)),('red',range(5,9))]+[(str(t),[t])for t in a]:
                    d=merge(a,numbers);x,p,e,maxi=stat(d,dv)
                    r=dict(source=name0,subset=tag,sigma=sigma,orders=lab,dRV=x,height=p,jk=e,max_jump=maxi,nblock=d.shape[2])
                    summaries.append(r)
                    if tag=='base'and sigma==3.4:
                        series.extend(dict(source=name0,orders=lab,dRV=v,cc=w) for v,w in zip(dv,cc(d.sum(2))))
                    if lab in ('full','CO')or (tag=='base'and sigma==3.4):
                        print(name0,tag,sigma,lab,*np.round([x,p,e,maxi],3),flush=True)
    save(DIF/(prefix+'empirical.csv'),summaries)
    save(DIF/(prefix+'cc.csv'),series)
if __name__=='__main__':check('com_' if 'comparison'in sys.argv else '')
