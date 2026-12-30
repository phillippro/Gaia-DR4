"""Differential H-band line shifts from the three uncombined apVisit files.

The only velocity supplied to this estimator is the barycentric correction.
Each detector is its own spectral order. Analyze each direction separately
so the interpolation and reference spectrum can trade places. Keep wavelength
support unchanged as the template is shifted. The extractions share photons.
"""
from sloan_data import ROOT,OUT,C,rd,summary,fits,np,combinations
from scipy.ndimage import binary_erosion, gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from itertools import permutations
from collections import defaultdict
def load(r,j):
    with fits.open(ROOT/r['file'])as H:
        y,e,flag,w,sky,skye,tr,tre=[u.data[j].astype(float)for u in H[1:9]]
    p=np.argsort(w);x=C*np.log(w[p])+float(r['bc'])
    assert np.all(np.diff(x)>0.)
    norm=np.median(y[y>0.])
    return np.array([x,y[p]/norm,e[p]/norm,flag[p],sky[p]/norm,tr[p],tre[p]])
def cuts(q,kind):
    x,y,e,flag,sky,tr,tre=q
    a=np.isfinite(q).all(axis=0)&(e>0.)&(e<.12)&(y>.15)&(y<1.8)&(flag==0)
    th,ex={'main':(.965,.11),'broad':(.87,.24),'clean':(.985,.08),'smooth':(.965,.11),
           'width':(.965,.11)}[kind]
    return a&(tr>th)&(tr<1.04)&(abs(sky)<ex)&(tre<.008)
def spectrum(q,kind):
    x,y,e=q[:3];ok=cuts(q,kind)
    if kind=='smooth':
        y=gaussian_filter1d(np.where(ok,y,1.),.70)
        ok=binary_erosion(ok,iterations=1)
    return x,y,e,ok
def pair(q,t,k,add=0.):
    x,y,err,ok=spectrum(q,k)
    T,Y,E,use=spectrum(t,k)
    T=T+add
    # The reference and the translated trial must both be usable
    # for all tested velocities. Reserve a guard on either side.
    Y=np.where(use,Y,1.)
    Z=CubicSpline(T,Y)
    margin=5.
    left=np.searchsorted(T,x-margin)-2
    right=np.searchsorted(T,x+margin)+2
    ok&=(left>=0)&(right<len(T))
    count=np.r_[0,np.cumsum(~use)]
    ok&=count[np.clip(right+1,0,len(T))]==count[np.maximum(left,0)]
    g=np.flatnonzero(ok)
    groups=g//340
    p=[]
    for b in np.unique(groups):
        i=g[groups==b]
        if len(i)<45:continue
        a=x[i];d=y[i];weight=1./np.hypot(err[i],np.interp(a,T,E))
        z0=(a-a.mean())/np.ptp(a)
        def loss(dv):
            shifted=Z(a+dv)
            fields=[np.ones(len(a)),z0,z0*z0,shifted,shifted*z0]
            if k=='width':fields.append(Z(a+dv,2)*30.)
            W=weight[:,None]*np.column_stack(fields)
            u=weight*d
            sol=np.linalg.lstsq(W,u,rcond=1.e-9)[0]
            w=u-W@sol
            return w@w
        fit=minimize_scalar(loss,bounds=(-margin,margin),method='bounded',options=dict(xatol=1.e-6))
        vel=fit.x
        h=.05;curv=(loss(vel+h)+loss(vel-h)-2.*fit.fun)/h**2
        if curv<.05 or abs(vel)>4.95:continue
        p.append(dict(block=int(b),pixels=len(i),wl=np.exp(np.mean(a)/C),dv=vel,
                 error=np.sqrt(2./curv),cost=fit.fun,null=loss(0.),check=fit.success))
    return p
def combine(x):
    v=np.array([r['dv']for r in x]);e=np.array([r['error']for r in x])
    assert len(v)>=3
    w=e**-2
    y=w@v/w.sum()
    for j in range(12):
        z=abs((v-y)/e)
        h=w/np.maximum(1.,z/2.5)
        y=h@v/h.sum()
    h/=h.sum();a=np.sqrt(((v-y)**2*h**2).sum()/(1.-h@h))
    return dict(blocks=len(v),pixels=sum(r['pixels']for r in x),dv=y,plain=np.average(v,weights=w),
                center=np.median(v),sigma=w.sum()**-.5,scatter=a,peak=max(h),gain=sum(r['null']-r['cost']for r in x))
def main():
    vis=rd(OUT/'sdss_visits.csv')
    inputs={(i,j):load(r,j)for i,r in enumerate(vis)for j in range(3)}
    parts=[];total=[];detail=[];wide=[]
    for k in ('main','broad','clean','smooth','width'):
        pairs={}
        for i,l in permutations(range(3),2):
            label=dict(mask=k,first=i,second=l)
            items=[]
            for j in range(3):
                u=inputs[i,j];v=inputs[l,j]
                blocks=pair(u,v,k)
                assert all(r['check']for r in blocks)
                detail.extend(dict(**label,order=j,**h)for h in blocks)
                items.extend(blocks)
                if len(blocks)>=3:parts.append(dict(**label,order=j,**combine(blocks)))
            w=combine(items);total.append(dict(**label,**w));pairs[i,l]=w
        for i,l in combinations(range(3),2):
            f=pairs[i,l];b=pairs[l,i]
            dx=.5*(f['dv']-b['dv']);c=.5*(f['dv']+b['dv'])
            dv=float(vis[l]['v'])-float(vis[i]['v'])
            ref=dict(mask=k,first=i,second=l,start=vis[i]['mjd'],end=vis[l]['mjd'],measured=dx,catalog=dv,
                     difference=dx-dv,asymmetry=c,error=max(f['scatter'],b['scatter'],f['sigma'],b['sigma']),
                     plus='',minus='')
            if k=='main':
                for key,step in [('plus',1.5),('minus',-1.5)]:
                    def obs(a,b,shift):
                        return combine([v for j in range(3)for v in pair(inputs[a,j],inputs[b,j],k,shift)])['dv']
                    ref[key]=.5*(obs(i,l,step)-obs(l,i,-step))-dx
            wide.append(ref)
            print(k,i,l,*[round(x,5)for x in (dx,c,dv,ref['error'])],ref['plus'],ref['minus'],flush=True)
    summary('segments',detail);summary('orders',parts)
    summary('directions',total);summary('velocities',wide)
if __name__=='__main__':main()

