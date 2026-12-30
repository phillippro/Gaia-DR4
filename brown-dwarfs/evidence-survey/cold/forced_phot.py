"""Measure J1316 in archived ZTF images, including non-detections.

Do not use catalogue target photometry in the fit. Estimate an
elliptical integrated Moffat from bright field sources. Fit signed
fluxes and background planes on fixed astrometric positions, using
control stars to update the position. Preserve alternative apertures,
the same transfer test on negative flux and a nominal seeing model.
"""
from select_list import *
import sys,os,numpy as np
from scipy.optimize import least_squares
from types import SimpleNamespace
from itertools import product
R=P/'ffi'/'forced'
SITES='ABNCDHJKLM'
ANCHORS='ADHJ'
def robust(y):return 1.482602218*np.median(abs(y-np.median(y)))
def f(v,k):return float(v[k])
def make_window(Y,pos,det,j,meta):
    n=Y.shape[-1];assert n==21
    yy,xx=np.indices((n,n))-10
    z=np.rint(pos[j])-pos[j]
    x=xx+z[0];y=yy+z[1]
    r=np.hypot(x,y)
    edge=np.min(np.r_[det[j]+.5,np.array([3071.5,3079.5])-det[j]])
    tag=SITES[j]
    g=f(meta,'GAIN');sat=f(meta,'SATURATE')
    seen=np.isfinite(Y[j])
    cut=seen&(Y[j]>.9*sat)
    valid=seen&~cut
    if sum(valid.ravel())<90 or sum((valid&(r<3.)).ravel())<9:return
    d=Y[j][valid].astype(float)
    offsets=pos-pos[j]
    others=np.linalg.norm(offsets,axis=1)
    x=x[valid];y=y[valid];r=r[valid]
    # The A and C responses overlap in the same stamp. Fit both
    # responses in the profile and in the local background for apertures.
    neigh=np.flatnonzero((others>0.)&(others<=14.8))
    sky=(r>6.)
    for k in neigh:sky&=np.hypot(x-offsets[k,0],y-offsets[k,1])>4.
    if sum(sky)<32:return
    med=np.median(d[sky]);s0=robust(d[sky])
    if not s0>0.:return
    sigma=max(s0,np.sqrt(max(med,0.)/g),1.)
    scale=f(meta,'SEEING')
    scale=min(max(scale,1.3),4.)
    peak=max(d[r<3.]-med)
    ok=np.ones(len(d),bool)
    ok[sky& (abs(d-med)>7.*sigma)]=False
    X=np.c_[np.ones(len(x)),x/10.,y/10.]
    active=ok&(r<7.)
    hl=sum(np.ravel(cut&(np.hypot(xx+z[0],yy+z[1])<4.)))
    missing=sum(np.ravel((~seen)&(np.hypot(xx+z[0],yy+z[1])<4.)))
    return SimpleNamespace(x=x,y=y,X=X,r=r,d=d,s=sigma,med=med,raw=s0,gain=g,peak=peak,edge=edge,tag=tag,
        j=j,scale=scale,sky=sky,ok=ok,saturated=hl,missing=missing,
        neighbours=offsets[neigh],n=len(d),dx=det[j][0],dy=det[j][1])
def subs(n):
    a,b=np.meshgrid(*[.5-(np.arange(n)+.5)/n]*2)
    return a.reshape(-1,1),b.reshape(-1,1)
ANGLES={n:subs(n)for n in (1,3,5,9,15)}
def psf(v,x,y,n=3):
    a,b=ANGLES[n]
    dx,dy,w,e,l,beta=v
    # e,l define a positive quadratic metric whose determinant is unity.
    r2=(w*.5)**2/np.expm1(np.log(2.)/beta)
    q=np.exp(e)
    X=(x-dx+a);Y=y-dy+b
    r=(q*X+l*Y)**2+(Y/q)**2
    return (beta-1.)/(np.pi*r2)*np.mean((1.+r/r2)**(-beta),axis=0)
def matrix(a,v,n=3):
    hits=[psf(v,a.x-u,a.y-w,n)for u,w in a.neighbours]
    q=psf(v,a.x,a.y,n)
    return np.column_stack([q,a.X]+hits)
def ls(A,y,w):
    M=A.T*w
    coef=np.linalg.solve(M@A,M)
    val=coef@y
    return val,coef
def shape(a):
    if a.saturated or a.missing or a.edge<5.5 or a.peak/a.s<12.:return
    prior=np.array([0.,0.,a.scale,0.,0.,3.])
    spread=np.array([.45,.45,.50,.1,.15,1.3])
    # For the profile fit allow the detector noise plus a modest core
    # model error. No such target-dependent weighting is used for B or N.
    w=a.ok/(a.s**2+np.maximum(a.d-a.med,0.)/a.gain+(.012*np.maximum(a.d-a.med,0.))**2)
    def cost(v):
        A=matrix(a,v)
        c,_=ls(A,a.d,w)
        return np.r_[np.sqrt(w)*(a.d-A@c),(v-prior)/spread]
    out=least_squares(cost,prior,loss='soft_l1',f_scale=2.5,ftol=1.e-7,xtol=1.e-6,max_nfev=35,
         bounds=([-.90,-.90,.85,-.28,-.43,1.32],[.90,.90,5.5,.28,.43,8.5]))
    v=out.x
    c,coef=ls(matrix(a,v),a.d,w)
    score=np.sqrt(2.*out.cost/sum(a.ok))
    success=out.success and abs(v[0])<.8 and abs(v[1])<.8 and score<2.9 and 1.<v[2]<5.25 and c[0]>0.
    return SimpleNamespace(v=v,score=score,ok=bool(success),name=a.tag,peak=a.peak/a.s,flux=c[0],nfev=out.nfev)
def estimate(a,ref,omit=None):
    g=[r for r in ref if r.ok and r.name!=omit]
    if not g:return np.array([0.,0.,a.scale,0.,0.,3.]),'none',0.
    z=np.stack([r.v for r in g]);w=np.array([min(r.peak,180.)**1.4/max(1.,r.score)**1.2 for r in g])
    mid=np.median(z,axis=0)
    w=w/(1.+np.sum(((z-mid)/np.array([.20,.20,.34,.09,.1,1.45]))**2,axis=1))**.5
    x=np.average(z,axis=0,weights=w)
    scatter=np.sqrt(np.average(((z[:,:2]-x[:2])**2).sum(1),weights=w))
    return x,''.join(r.name for r in g),scatter
def apertures(a,v,A,mask,frac=15):
    # Estimate sky and any contaminant using pixels exterior to the
    # aperture. Remove residual target leakage by projecting the unit
    # target PSF through the identical pixel weights.
    ext=(mask&(a.r>5.75))
    H=A[:,1:]
    _,M=ls(H,a.d,ext.astype(float))
    X,Y=ANGLES[frac]
    rr=np.hypot(a.x-v[0]+X,a.y-v[1]+Y)
    for radius in (2.,3.,4.5):
        h=(rr<radius).mean(0)*mask
        c=h-(h@H)@M
        f=c@A[:,0]
        if f<.23:continue
        yield 'ap'+str(int(radius*10)),c/f,f
def measure(a,tag,v,ref,scatter):
    A=matrix(a,v,5);ok=a.ok.copy()
    # The sky noise sets the detection weight even for a non-detection.
    # Iterate only the brighter fitted sources' shot-noise contribution.
    s2=np.full(a.n,a.s*a.s)
    for j in range(3):
        coef,M=ls(A,a.d,ok/s2)
        mu=np.zeros_like(a.d)
        if a.tag in ANCHORS:mu+=max(coef[0],0.)*A[:,0]
        for k in range(len(a.neighbours)):mu+=max(coef[4+k],0.)*A[:,4+k]
        s2=a.s**2+mu/a.gain
        # Do not mask based on the fitted central flux.
        if j==0:ok&=(a.r<5.)|(abs((a.d-A@coef)/s2**.5)<6.)
    e=a.d-A@coef
    z=e/np.sqrt(s2+np.maximum(coef[0],0.)*A[:,0]/a.gain)
    mask=ok&(a.r<4.)
    q=robust(z[mask]);chi=np.sqrt(np.mean(z[mask]**2))
    qf=1.-np.sum(A[~ok,0])/np.sum(A[:,0])
    test=psf(v,a.x,a.y,9)
    methods=[('psf',M[0],1.)]
    if tag=='ensemble':
        methods.extend(list(apertures(a,v,A,ok)))
    # Draw synthetic offsets on a circle and perturb the profile width.
    checks=[np.array(g)for g in [[.1,0,0,0,0,0],[-.1,0,0,0,0,0],[0,.1,0,0,0,0],[0,-.1,0,0,0,0],
                                [0,0,.10,0,0,0],[0,0,-.10,0,0,0]]]
    tr=np.stack([psf(v+g,a.x,a.y,5)for g in checks])
    noise=s2.copy()
    if a.tag not in ANCHORS:noise+=max(0.,coef[0])*A[:,0]/a.gain
    for name,c,frac in methods:
        f=c@a.d;err=np.sqrt(noise@(c*c))
        transfer=abs(c@A[:,0]-1.)
        old=c@(a.d-140.*A[:,0]+4.*a.X[:,0]+3.*a.X[:,2])
        checkoff=max(abs(c@A[:,1:]))
        check=abs(old-f+140.)
        assert max(transfer,check,checkoff)<2.e-5,(a.tag,name,check,checkoff)
        u=tr@c
        yield dict(mode=tag,method=name,anchors=ref,scatter=scatter,flux=f,sigma=err,raw=f*frac,
            sn=f/err,sky=coef[1],quality=qf,scatter_z=q,chi=chi,outlier=np.max(abs(z[mask])),
            claimed=frac,dx=v[0],dy=v[1],width=v[2],e=v[3],skew=v[4],beta=v[5],inject=check,
            leakage=checkoff,response=transfer,quad=abs(test@c-1.),offset=max(abs(u[:4]-1.)),
            wider=u[-2],tighter=u[-1])
def frame(r,Y,pos,det):
    stamps=[];ref=[]
    for j,c in enumerate(SITES):
        a=make_window(Y,pos,det,j,r)
        if not a:continue
        stamps.append(a)
        if c in ANCHORS:
            s=shape(a)
            if s is not None:ref.append(s)
    status=[];results=[]
    for a in stamps:
        hdr=dict(pid=r['pid'],expid=r['id'],site=a.tag,edge=a.edge,x=a.dx,y=a.dy,n=a.n,sky_mad=a.raw,noise=a.s,
             peak=a.peak,missing=a.missing,saturated=a.saturated)
        rr=next((z for z in ref if z.name==a.tag),None)
        v,ids,s=estimate(a,ref)
        status.append(dict(**hdr,attempt=int(rr is not None),valid=int(rr is not None and rr.ok),members=ids,
                    cost=rr.score if rr else '',width=rr.v[2]if rr else '',beta=rr.v[-1]if rr else '',
                    nfev=rr.nfev if rr else '',displacement_x=rr.v[0]if rr else '',displacement_y=rr.v[1]if rr else ''))
        if a.saturated or a.missing or a.edge<4.:continue
        choices={'ensemble':(v,ids,s),'header':(np.array([0.,0.,a.scale,0.,0.,3.]),'header',0.)}
        if a.tag in 'ABN':choices['noA']=estimate(a,ref,'A')
        if a.tag in ANCHORS and a.tag!='A':choices['leave']=estimate(a,ref,a.tag)
        if a.tag in 'BN':choices['zero']=(np.r_[0.,0.,v[2:]],ids,s)
        for code,(vv,k,err)in choices.items():
            for z in measure(a,code,vv,k,err):
                scale=10.**(.4*(20.-float(r['MAGZP'])))
                results.append(dict(**hdr,**z,scaled=z['flux']*scale,unc=z['sigma']*scale))
    return status,results
def main(tag,src,size,i):
    root=R/tag;root.mkdir(exist_ok=True)
    meta=rd(R/(src+'.csv'))
    ids=list(range(i*size,min((i+1)*size,len(meta))))
    assert ids
    a=[];b=[]
    with np.load(R/(src+'.npz'))as g:
        assert ''.join(g['sites'])==SITES and list(g['ids'])==[v['pid']for v in meta]
        y=g['data'];v=g['pos'];d=g['det']
        for j in ids:
            m,h=frame(meta[j],y[j],v[j],d[j])
            a+=m;b+=h
            print(i,j,meta[j]['id'],len(m),len(h),flush=True)
    save(root/f'status_{src}_{i}.csv',a)
    save(root/f'fit_{src}_{i}.csv',b)
if __name__=='__main__':main(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
