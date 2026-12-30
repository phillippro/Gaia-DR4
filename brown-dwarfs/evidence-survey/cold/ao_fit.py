"""Fit a pair of NIRC2 point sources in native pixels.

Search a reflected image without using any literature offsets. The
secondary fit can then use an empirical core or a parametric PSF. Fit each
exposure separately. The choice of plate is applied only at the end.
"""
from select_list import *
import sys,os,time
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import median_filter,map_coordinates,gaussian_filter,spline_filter
from collections import defaultdict
AO=P/'ao';S0=AO/'stamps';Q=AO/'solutions'
ST=AO/'work'
MODES=('sky','header','raw','flip','other')
def readchips(k):
    info=rd(S0/f'{k}.csv')
    with np.load(S0/f'{k}.npz')as z:
        a={t:z[t].astype(float)for t in z.files}
    assert len(info)==len(a['raw'])and max(abs(a['err']).ravel())<.01
    return info,a
def basis(x,y):return np.array([1.,x,y,x*x,y*y,x*y,x*x*x,y*y*y,x*x*y,x*y*y])
def rel(mat,xx,yy,u,v):
    dx=basis(xx+u,yy+v)-basis(xx,yy)
    return dx@mat
def pack(mat,q,xx,yy,u,v,ratio):
    R=rel(mat,xx,yy,u,v)
    q.update(dx=u,dy=v,x=xx,y=yy,flux=ratio,dmag=-2.5*np.log10(max(ratio,1.e-10)))
    for name,(x,y)in zip(MODES,R):
        q[name+'_e']=x;q[name+'_n']=y;q[name+'_sep']=np.hypot(x,y)
        q[name+'_pa']=np.degrees(np.arctan2(x,y))%360.
    return q
def mad(v):
    return 1.4826*np.nanmedian(abs(v-np.nanmedian(v)))
def coord(n):
    u=np.arange(-(n//2),n//2+1.)
    return np.meshgrid(u,u)
def prep(z):
    assert z.shape[0]==z.shape[1] and len(z)%2
    U,V=coord(len(z));r=np.hypot(U,V);bg=r>33.
    y=z-np.nanmedian(z[bg])
    noise=max(1.e-5,mad(y[bg]))
    y=np.where(np.isfinite(y),y,0.)
    m=median_filter(y,3)
    peak=np.percentile(m[r<4.],98)
    assert peak>0
    # Suppress isolated deviant pixels. Preserve the sampling of the
    # Airy core and exclude replaced values from the objective.
    hot=(abs(y-m)>np.maximum(noise*7.,1.15*abs(m)+peak*.008))|~np.isfinite(z)
    v=np.where(hot,m,y)/peak
    err=noise/peak
    return U,V,v,hot,peak,err
def moffat(x,y,r,c,a,beta):
    # Ellipse parameterized by an axial stretch and a shear.
    z=((x+c*y)**2*np.exp(a)+y*y*np.exp(-a))*(4.*(2.**(1./beta)-1.))/(r*r)
    return (1.+z)**-beta
def psf(x,y,p,model):
    w,h,ratio,c,angle=p[3:8]
    b=(2.65 if model!='broad'else 5.0)
    return moffat(x,y,w,c,angle,b)+ratio*moffat(x,y,h,c*.4,angle*.4,1.7)
def pixels(x,y,p,model):
    z=psf(x-p[0],y-p[1],p,model)
    if len(p)>11:
        z+=p[13]*psf(x-p[0]-p[11],y-p[1]-p[12],p,model)
    return p[2]*z+p[8]+p[9]*x+p[10]*y
def solve(s,model,init=None,pair=None):
    X,Y,D,hot,peak,noise=s
    mask=(np.hypot(X,Y)<(21 if model=='short'else 27))&~hot
    u,v,y=X[mask],Y[mask],D[mask]
    lo=[-3.,-3.,.03,1.4,6.3,.001,-.55,-.6,-.20,-.01,-.01]
    hi=[3.,3.,5.,10.,60.,5.,.55,.6,.2,.01,.01]
    if init is None:init=np.array([0.,0.,.98,4.,22.,.20,0.,0.,0.,0.,0.])
    if pair is not None:
        x0,y0,val=pair
        lo+=[x0-3.,y0-3.,.00001];hi+=[x0+3.,y0+3.,.98]
        init=np.r_[init,x0,y0,max(.003,min(float(val),.8))]
    # Use the same initial weights for a single or double fit.
    floor=max(noise,.001)
    den=np.sqrt(floor**2+.003**2*abs(y)+(.018*np.maximum(y,0.))**2)
    ref=lambda p:(pixels(u,v,p,model)-y)/den
    res=least_squares(ref,np.clip(init,np.array(lo)+1.e-6,np.array(hi)-1.e-6),bounds=(lo,hi),
            loss='soft_l1',f_scale=2.6,x_scale='jac',max_nfev=98,ftol=2.e-7,gtol=1.e-7)
    return res.x,res.cost,res.success
def clean(s,p):
    X,Y,D,hot,*_=s
    z=D-p[8]-p[9]*X-p[10]*Y
    z=np.where(hot,median_filter(z,3),z)
    return spline_filter(z)
def evaluate(Z,x,y):
    c=len(Z)//2
    return map_coordinates(Z,[y+c,x+c],order=3,prefilter=False,mode='constant',cval=0.)
def centered(s,p):
    x,y=coord(83)
    return evaluate(clean(s,p),x+p[0],y+p[1])
def odd(z):
    sym=z-z[::-1,::-1]
    return gaussian_filter(sym,1.1)-gaussian_filter(sym,4.)
def search(z,rmin=8.,rmax=33.):
    u,v=coord(len(z));x=np.hypot(u,v)
    w=(x>=rmin)&(x<=rmax)
    i=np.unravel_index(np.argmax(np.where(w,z,-np.inf)),x.shape)
    dx=u[i];dy=v[i]
    ann=abs(x-x[i])<1.9
    ok=(np.hypot(u-dx,v-dy)>4.2)&(np.hypot(u+dx,v+dy)>4.2)
    return dx,dy,z[i],z[i]/max(mad(z[ann&ok]),1.e-7)
def duplicate(s,p,dx,dy,mode):
    # Fit the reflected difference around the candidate with a shifted
    # empirical copy of the primary. Fit a local residual background.
    d=clean(s,p)
    i,j=coord(15);r=4.5 if mode=='local' else 6.5
    use=i*i+j*j<r*r
    x,y=i[use],j[use]
    tx,ty=p[:2];u=dx+x;v=dy+y
    even=evaluate(d,tx+u,ty+v)
    if mode!='plane':even-=evaluate(d,tx-u,ty-v)
    sig=max(s[-1]*1.6,.002)
    if mode=='curve':Z=np.c_[x,y,x*x,y*y,x*y]
    else:Z=np.c_[x,y]
    def res(q):
        col=evaluate(d,tx+x-q[0],ty+y-q[1])
        return (q[2]*col+q[3]+Z@q[4:]-even)/sig
    lo=np.r_[-3.,-3.,1.e-5,-.3,np.full(Z.shape[1],-.1)]
    hi=np.r_[3.,3.,1.,.3,np.full(Z.shape[1],.1)]
    t=np.r_[0.,0.,.09,0.,np.zeros(Z.shape[1])]
    g=least_squares(res,t,bounds=(lo,hi),loss='soft_l1',f_scale=2.,max_nfev=55)
    return dx+g.x[0],dy+g.x[1],g.x[2],g.cost,g.success
def data(k,s,a,i):
    rec=s[i]
    return dict(key=k,i=int(rec['i']),date=rec['date'],band=rec['filter'],X=rec['x'],Y=rec['y'],noise=a[-1],peak=a[-2],
          nhot=int(a[3][25:78,25:78].sum()))
def run(k,model):
    ls,a=readchips(k)
    Q.mkdir(exist_ok=True);ST.mkdir(exist_ok=True)
    raw=a['raw']-a['bg']
    if model=='original':raw=a['raw']
    temp=[];g=[]
    for i,z in enumerate(raw):
        s=prep(z)
        p,c,ok=solve(s,model)
        o=centered(s,p)
        q=odd(o)
        row=data(k,ls,s,i);dx,dy,h,hx=search(q)
        lc=np.max(odd(o-np.zeros_like(o))) # diagnostic only
        row.update(model=model,x=p[0],y=p[1],fwhm=p[3],halo=p[4],amp=p[5],cost=c,ok=int(ok),px=dx,py=dy,high=h,score=hx,full=lc)
        g.append(row);temp.append((s,p,c,ok,o,q))
    # Search a single stack in instrument coordinates for this visit.
    # Where orientation varies, analyzed separately by season instead.
    if k not in ('w07','w05','w25','w34a'):raise ValueError(k)
    result=[];results=[]
    for date in sorted(set(v['date']for v in g)):
        ids=[i for i,r in enumerate(g)if r['date']==date]
        dd=np.array([temp[j][-1]for j in ids])
        dx,dy,height,score=search(np.median(dd,axis=0))
        print(k,model,date,len(ids),dx,dy,height,score,flush=True)
        for i in ids:
            s,p,c,ok,o,q=temp[i]
            # Determine position without this exposure and its dither.
            same=lambda j:np.hypot(float(g[i]['X'])-float(g[j]['X']),float(g[i]['Y'])-float(g[j]['Y']))<25.
            ix=[j for j in ids if not same(j)]
            if len(ix)<2:ix=[j for j in ids if j!=i]
            ux,uy,ht,sc=search(np.median([temp[j][-1] for j in ix],axis=0))
            r=data(k,ls,s,i)
            meta=dict(model=model,pool_dx=dx,pool_dy=dy,peak=height,score=score,xval_dx=ux,xval_dy=uy,xval_h=ht,xval_stat=sc,
                      holdset=len(ix),dev=np.hypot(ux-dx,uy-dy),ok_single=int(ok),cost_single=c)
            if model in ('analytic','original','short','broad'):
                pf,v,good=solve(s,model,p,[ux,uy,ht])
                r.update(meta);r.update(cost=v,ok=int(good),gain=c-v,fwhm=pf[3])
                row=pack(a['mat'][i],r,pf[0],pf[1],*pf[11:])
            else:
                mx,my,wgt,v,good=duplicate(s,p,ux,uy,model)
                r.update(meta);r.update(cost=v,ok=int(good),gain='',fwhm=p[3])
                row=pack(a['mat'][i],r,p[0],p[1],mx,my,wgt)
            result.append(row)
    save(Q/f'fit_{k}_{model}.csv',result)
    if model=='analytic':
        save(Q/f'stars_{k}.csv',g)
        np.savez_compressed(ST/f'analysis_{k}.npz',Z=np.stack([r[4]for r in temp]),P=np.stack([r[1]for r in temp]))
def main():
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    k,v=sys.argv[1:3]
    x=[(q,y)for q in k.split(',')for y in v.split(',')]
    run(*x[i])
if __name__=='__main__':main()
