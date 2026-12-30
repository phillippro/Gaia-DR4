"""Fit a rotating point source in differences of independent MIRI roll visits."""
from miri import *
from scipy.special import j1
def shape(x,y,s,model):
    t=(x*x+y*y)/(s*s)
    if model=='gauss':return np.exp(-.5*t)
    if model=='moffat':return (1.+t*(2**(1./2.5)-1.)/(2.*np.log(2.)))**(-2.5)
    if model=='airy':
        r=np.maximum(1.e-8,1.61634*np.sqrt(t/(2.*np.log(2.))))
        return (2.*j1(r)/r)**2
    raise ValueError(model)
def init(i):
    a,b=get(i),get(i+3)
    assert a['filter']==b['filter']
    sky=[];maps=[]
    for d in (a,b):
        x,y=np.indices(d['z'].shape)[::-1]
        u,v=xy2sky(d['w'],x,y,d['x0'],d['y0'])
        sky.append(np.stack([u,v],axis=-1))
        maps.append(np.linalg.inv(d['w'].pixel_scale_matrix*3.6e6))
    return a,b,np.array(sky),np.array(maps)
def xy(ss,v):
    return np.array([sky2xy(d['w'],*v,d['x0'],d['y0']) for d in ss[:2]])
def fit(ss,guess,*,z=None,model='gauss',rad=3.45,order=1,free=True,relative=False,weight=1.,robust=True):
    a,b,sky,maps=ss
    if z is None:z=a['z']-weight*b['z']
    sig=a['sig']
    center=xy(ss,guess)
    y,x=np.indices(z.shape)
    X,Y=center.mean(0)
    mask=((x-X)**2+(y-Y)**2<(rad*sig)**2)&np.isfinite(z)
    x,y=x[mask],y[mask]
    q=z[mask];w=(x-X)/sig;v=(y-Y)/sig
    B=np.array([np.ones(len(x)),w,v,w*w,w*v,v*v])[:[1,3,6][order]]
    def psf(p):
        # Compute the sky increments at the aperture, using the local CD matrix for small moves.
        c=center+(maps@p[:2])
        S=shape(x-c[0,0],y-c[0,1],p[2],model)
        T=shape(x-c[1,0],y-c[1,1],p[2],model)
        return S-weight*p[3]*T
    P=[0.,0.,sig,1.]
    A=np.vstack([psf(np.array(P)),B]).T
    bh=np.linalg.lstsq(A,q,rcond=None)[0]
    sd=max(.01,np.median(abs(A@bh-q))*1.4826)
    def fn(p):return (p[4]*psf(p)+p[5:]@B-q)/sd
    deltas=[210.,210.,sig*(.28 if free else .000001),(.25 if relative else .000001)]
    lo=np.r_[np.subtract(P,deltas),np.full(len(B)+1,-np.inf)]
    hi=np.r_[np.add(P,deltas),np.full(len(B)+1,np.inf)]
    out=least_squares(fn,np.r_[P,bh],bounds=(lo,hi),loss='soft_l1' if robust else 'linear',max_nfev=110,ftol=1.e-8)
    x,y,r,s,amp=out.x[:5]
    std=np.sqrt(np.maximum(0.,np.diag(np.linalg.pinv(out.jac.T@out.jac))))*np.std(out.fun)
    return dict(east=x+guess[0],north=y+guess[1],sigma_pix=r,ratio=s,peak=amp,rms=np.std(out.fun)*sd,
        formal_e=std[0],formal_n=std[1],delta=np.hypot(x,y),ok=out.success)
def save(fn,rows):
    with open(HERE/f'{fn}.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def run():
    out=[];single=[]
    for i in range(3):
        ss=init(i)
        guess=(-1020.,-890.)
        for d in ss[:2]:
            xc,yc=sky2xy(d['w'],*guess,d['x0'],d['y0'])
            for free in (False,True):
                vals=gfit(d['z'],xc,yc,d['sig'],rad=3.45*d['sig'],free=free)
                e,n=xy2sky(d['w'],*vals[:2],d['x0'],d['y0'])
                single.append(dict(filter=d['filter'],roll=d['roll'],mjd=d['time'],free=free,east=e,north=n,peak=vals[2],width=vals[3],rms=vals[4]))
        u=[]
        for profile in ('gauss','airy','moffat'):
            for radius in (2.9,3.45,4.1):
                for order in (1,2):
                    for free,rel in [(True,False),(False,False),(True,True)]:
                        r=fit(ss,guess,model=profile,rad=radius,order=order,free=free,relative=rel)
                        row=dict(filter=ss[0]['filter'],method=profile,rad=radius,order=order,free=free,ratiofree=rel,**r)
                        out.append(row);u.append([r['east'],r['north'],r['peak'],r['rms']])
        print(i,fit(ss,guess),np.round(np.percentile(u,[16,50,84],0),2),flush=True)
    save('miri_variants',out);save('miri_single',single)
if __name__=='__main__':run()

