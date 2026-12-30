"""Sensitivity to PSF halo and to a common shape versus two free cores.

In particular evaluate 2013 K and 2014 January K, whose core widths
are comparable to the separation. No external orbit prior.
"""
from ao_binary import *
import ao_binary as core
def dual(item,model):
    u,d,sd,heights,dets,peak=item
    inside=np.minimum(*[np.hypot(x-p,y-q)for p,q in u])<12.0
    use=inside&np.isfinite(d)
    xx=x[use];yy=y[use];obs=d[use]
    def psf(p,q,w,g1,g2,k):
        X=xx-p;Y=yy-q
        a=((1.+g1)*X+g2*Y)/w;b=((1.-g1)*Y+g2*X)/w
        return (1.+(a*a+b*b)*4.*np.expm1(np.log(2.)/k))**(-k)
    def value(b,mode=0):
        p,q,h,r,s,j,w,e,g,f,a,c,t,m,n,l=b
        scale=3.5 if model!='soft' else 1.8
        def image(p,q):
            return psf(p,q,w,e,g,scale)+t*psf(p,q,m,n,l,2.5)
        return (0. if mode==1 else h*image(p,q))+(0. if mode==2 else j*image(r,s))+f+a*xx+c*yy-obs
    l=np.array([*(u[0]-2.7),.01,*(u[1]-2.7),.01,1.0,-.43,-.43,-1.,-.05,-.05,.001,5.,-.37,-.37])
    h=np.array([*(u[0]+2.7),4.,*(u[1]+2.7),4.,6.5,.43,.43,1.,.05,.05,15.,23.,.37,.37])
    a=np.array([*u[0],heights[0]*.68,*u[1],heights[1]*.68,2.5,0.,0.,0.,0.,0.,.55,7.,0.,0.])
    e=max(.005,1.5*sd)
    def fun(z):return np.r_[value(z),e*np.array([z[7],z[8],z[-1],z[-2]])/.25]
    m=least_squares(fun,a,bounds=(l,h),loss='soft_l1',f_scale=e,x_scale='jac',max_nfev=150,ftol=1.e-8)
    p,q,a1,r,s,a2,w,ex,ey,_,_,_,t,v,exx,eyy=m.x
    h1,h2=a1*(1.+t),a2*(1.+t)
    residual=value(m.x)
    dispersion=1.4826*np.median(abs(residual))
    loss=lambda z:np.sum(np.hypot(e,z)-e)
    gains=[loss(value(m.x,i))-loss(residual) for i in (1,2)]
    return dict(valid=1,ok=int(m.success),x1=p,y1=q,x2=r,y2=s,z1=h1,z2=h2,w=w,
        e1=ex,e2=ey,dm=-2.5*np.log10(a2/a1),delta=np.hypot(r-p,s-q),init=np.linalg.norm(u[1]-u[0]),
        snr=min(h1,h2)/max(dispersion,sd),det1=dets[0],det2=dets[1],med=dispersion,noise=sd,peak=peak,
        similar=2.*min(gains)/max(1.e-10,sum(gains)),gain=min(gains),maxerr=max(abs(residual)),
        dev=max(abs(residual))/(h1+h2),h1=h1*peak,h2=h2*peak,cost=m.cost,loss=loss(residual),npix=len(residual),
        shift=max(np.linalg.norm(m.x[:2]-u[0]),np.linalg.norm(m.x[3:5]-u[1])),
        halo=t,whalo=v,xhalo=exx,yhalo=eyy)
if __name__=='__main__':
    k='w02w'
    rows=rd(D0/f'{k}.csv')
    with np.load(D0/f'{k}.npz')as a:d=a['raw'].astype(float)-a['bg']
    out=[]
    for idx,h in enumerate(rows):
        t=detector(d[idx],False)
        if t is None:continue
        for op in ('dual','soft'):
            r=dict(i=h['i'],idx=idx,model=op,**dual(t,op))
            out.append(r)
            if op=='dual':print(k,h['i'],r['delta'],r['w'],r['ok'],flush=True)
    save(OUT/f'w02_halo_{k}.csv',out)
