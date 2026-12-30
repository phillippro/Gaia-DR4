"""NIRI f/32 astrometry from native coadds.

Blindly recover a third light source at A with a signed residual map.
In a second analysis compare A against B, the local PSF control. No
Gaia AL, Keck Aa-Ab position or orbital elements train either search.
The AoI for the wide B cutout was deliberately seeded. A new dither
must predict the direction of the signal in the omitted exposure.
"""
from niri_plate import *
from scipy.signal import fftconvolve
VARIANTS=('model','broad','odd','psf','sky','kernel','wings','positive','core')
def chip(z,limit=False):
    X,Y=coord(len(z));R=np.hypot(X,Y)
    y=z-np.nanmedian(z[R>22.])
    v=np.isfinite(y)
    y=np.where(v,y,0.)
    n=max(mad(y[v&(R>22.)]),.02)
    sm=median_filter(y,3)
    h=np.max(sm[R<4.])
    assert h>0.
    bad=(abs(y-sm)>np.maximum(6.*n,1.4*abs(sm)+.012*h))|~v
    out=np.where(bad,sm,y)/h
    if limit:bad|=z>5700.
    return X,Y,out,bad,h,n/h
def peak(z,model):
    X,Y,D,bad,H,N=z
    u=(X*X+Y*Y<=5.7**2)&~bad
    x,y=X[u],Y[u]
    def res(arg):
        dx,dy,h,f,k,c,b,g,j=arg
        return (h*moffat(x-dx,y-dy,f,k,c,3.5)+b+g*x+j*y-D[u])/max(N,.003)
    a=least_squares(res,[0.,0.,1.,3.,0.,0.,0.,0.,0.],
           bounds=([-2.5,-2.5,.05,1.25,-.65,-.6,-.3,-.1,-.1],[2.5,2.5,6.,9.,.65,.6,1.,.1,.1]),
           x_scale='jac',loss='soft_l1',f_scale=2.,max_nfev=100)
    return a.x
def fitmap(r,img,model):
    p=chip(img[0],model=='core');q=chip(img[1])
    pa=peak(p,model);pb=peak(q,model)
    X,Y,D,bad,H,N=p
    t=matrix(r,asvec(r,'A')+pa[:2])
    axis=np.arange(-245.,245.1,7.)
    E,M=np.meshgrid(axis,axis)
    uv=np.linalg.solve(t,np.stack([E.ravel(),M.ravel()])).reshape((2,)+E.shape)
    analytic=model in ('model','broad','odd','core')
    if analytic:
        out,c,ok=solve(p,model)
        dot=clean(p,out)
        if model=='odd':
            # Odd part after core centering.
            z=evaluate(dot,X+out[0],Y+out[1])
            diff=z-z[::-1,::-1]
            clean0=gaussian_filter(diff,1.1)-gaussian_filter(diff,4.)
            grid=evaluate(spline_filter(clean0),*uv)
        else:
            diff=D-pixels(X,Y,out,model)
            clean0=gaussian_filter(np.where(bad,0.,diff),1.18)
            grid=evaluate(spline_filter(clean0),uv[0]+out[0],uv[1]+out[1])
    else:
        # Fit the brighter blended A as a template for B, then
        # subtract a shifted copy and add the second-order echo.
        D=q[2];bad=q[3];mask=(X*X+Y*Y<=17.**2)&~bad
        if model=='wings':mask&=X*X+Y*Y>=1.7**2
        x,y=X[mask],Y[mask];data=D[mask]
        den=np.sqrt(max(.0025,q[-1])**2+(.033*data)**2+.003**2*abs(data))
        obj=spline_filter(p[2])
        A=[np.ones_like(x),x/16.,y/16.]
        if model=='sky':A+=[x*x/200.,y*y/200.,x*y/200.]
        if model=='kernel':
            # Shape mismatch between the two lines of sight.
            f=gaussian_filter(p[2],1.)
            dy,dx=np.gradient(f)
            A+=[z[mask] for z in [np.gradient(dx,axis=1),np.gradient(dy,axis=0),np.gradient(dx,axis=0),
                         gaussian_filter(f,3.)-gaussian_filter(f,7.)]]
        A=np.stack(A,axis=1)
        k=A.shape[1]
        def fun(v):
            u=x-v[0];w=y-v[1]
            main=evaluate(obj,u,w)
            if len(v)>3+k:
                a,b,f=v[-3:]
                main=main+f*evaluate(obj,u-a,w-b)+f*f*evaluate(obj,u-a*2.,w-b*2.)
            return (main*v[2]+A@v[3:3+k]-data)/den
        v=np.r_[pb[:2]-pa[:2],1.,np.zeros(k)]
        lo=np.r_[v[:2]-1.8,.25,np.full(k,-.5)]
        hi=np.r_[v[:2]+1.8,3.5,np.full(k,.5)]
        def solve_psf(v,l,u):
            return least_squares(fun,v,bounds=(l,u),x_scale='jac',loss='soft_l1',f_scale=2.,max_nfev=80,ftol=3.e-8)
        g=solve_psf(v,lo,hi)
        ok=g.success;c=g.cost
        diff=np.zeros_like(X)
        diff[mask]=np.clip(fun(g.x),-7.,7.)
        center=np.exp(-.5*((X-pa[0])**2+(Y-pa[1])**2)/1.35**2)
        delta=fftconvolve(diff,center[::-1,::-1],mode='same')/np.sqrt(np.sum(center**2))
        grid=evaluate(spline_filter(delta),uv[0]+g.x[0],uv[1]+g.x[1])
        if model=='positive':grid=-grid
    def find(z):
        ok=(E**2+M**2>85.**2)&(E**2+M**2<230.**2)
        k=np.unravel_index(np.argmax(np.where(ok,z,-np.inf)),z.shape)
        other=ok&(np.hypot(E-E[k],M-M[k])>58.)
        return np.array([E[k],M[k]]),k,(z[k]-np.median(z[other]))/max(mad(z[other]),1.e-8)
    def local(train,ntags,diag):
        seed,j,s=find(train)
        w,jb,s0=find(grid)
        initial=np.linalg.solve(t,seed)
        if analytic:
            if model=='odd':
                dx,dy,f,b,success=duplicate(p,out,*initial,'local')
                d=np.array([dx,dy]);xa=out[:2];xb=pb[:2];gain=np.nan
            else:
                pp,b,success=solve(p,model,out,[*initial,.075])
                xa=pp[:2];xb=pb[:2]
                d,f=pp[-3:-1],pp[-1];gain=c-b
        else:
            sign=1. if model=='positive'else -1.
            sol=solve_psf(np.r_[g.x,initial,sign*.075],np.r_[lo,initial-2.5,min(sign*.4,sign*.00001)],
                        np.r_[hi,initial+2.5,max(sign*.4,sign*.00001)])
            b=sol.cost;success=sol.success
            d=sol.x[-3:-1];f=abs(sol.x[-1]);xa=pa[:2];xb=xa+sol.x[:2]
            gain=c-b
        h=dict(i=r['index'],file=r['file'],time=r['time'],model=model,date=r['date'],band=band(r),
             sec=r['sec'],coadds=r['frames'],peak=r['A_peak'],high=r['A_high'],noise=N,bnoise=q[-1],fwhm=pa[3],
             afit=pa[2],bfit=pb[2],ratioB=pb[2]*q[-2]/(pa[2]*H),ok=int(success and ok),train=ntags,dev=np.linalg.norm(w-seed),
             blindE=seed[0],blindN=seed[1],indivE=w[0],indivN=w[1],score=s,held=grid[j],own_score=s0,shift=np.linalg.norm(d-initial),
             xa=xa[0],ya=xa[1],xb=xb[0],yb=xb[1],ux=d[0],uy=d[1],f=f,dm=-2.5*np.log10(f),cost=b,gain=gain,**diag)
        return dict(**h,**measure(r,xa,xb,d))
    return grid,find,local
def band(r):
    return r['filt'].split('_')[0].replace('PK50','Y')
def run(model,day='all'):
    DEST.mkdir(exist_ok=True)
    hdr,z=getdata()
    ids=[i for i,r in enumerate(hdr) if float(r['sec'])<9. and float(r['B_edge'])>=20
          and (day=='all'or r['date']==day)]
    groups=defaultdict(list)
    for i in ids:groups[hdr[i]['date']].append(i)
    out=[]
    for date,a in groups.items():
        fits={i:fitmap(hdr[i],z[i],model)for i in a}
        def agg(tags):return np.median([fits[j][0] for j in tags],axis=0)
        # K-band trains the blind search. At other wavelengths predict
        # the position from a different dither as well as another band.
        anchors=[j for j in a if band(hdr[j]).startswith('K')]
        fn=fits[anchors[0]][1];x,b,score=fn(agg(anchors))
        for i in a:
            omit=[j for j in anchors if np.linalg.norm(asvec(hdr[i],'A')-asvec(hdr[j],'A'))>70.]
            assert len(omit)>=2
            h=fits[i][2](agg(omit),len(omit),dict(allE=x[0],allN=x[1],allS=score))
            out.append(h)
        print(model,date,len(a),len(anchors),x,score,flush=True)
    save(DEST/f'fit_{day}_{model}.csv',out)
if __name__=='__main__':
    run(sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],sys.argv[2])
