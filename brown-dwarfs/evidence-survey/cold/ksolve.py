"""Independent stellar velocities from the extracted K spectra.

Use the line information orthogonal to nuisance directions for continuum,
PCA atmospheric absorption, stationary wavelength shifts and slit tilt.
The original A-star references set the dispersion relation, while other
orders on the target set the prior for the nod zero point. Line-specific
template errors are removed later using paired differences within orders.
"""
from kccf import *
RES=N/'shifts'
def sample(i):
    return i in M and clean(i) and not (56<=i<76) and name(i)!='compA'
def tempstar(key):
    return {'w04B':(1900,19.,-59.),'w12A':(3300,5.,-29.),'w12B':(2200,15.,-30.),
            'compB':(3300,7.,56.),'compA':(3500,4.,56.)}[key]
def prior(i,j,sl,st):
    s=[r for (h,k),r in st.items()if h==i and k!=j and k in (0,1,2,4,5,6,7)]
    v=np.array([float(r['shift']) for r in s]);e=np.array([float(r['sig'])for r in s])
    # The scale of order-to-order variation is empirical. Impose a much
    # weaker prior for the single transferred September reference.
    c=np.median(v)
    for n in range(6):
        w=1./(e**2+.35**2+((c-v)/2.5)**2)
        c=w@v/w.sum()
    t=.5 if j<7 else .9
    if setting(i)=='SA':t=1.8
    return c,np.sqrt(t**2+1./w.sum())
def basis(i,j,sl,st,f,e,y0,T0,rule):
    # Use all available science pixels after removing the detector edges,
    # deeply absorbed lines, high-background rows and gross outliers.
    med=np.nanmedian(f)
    s=np.nanmedian(e)
    if med<3 or s<=0.:return
    h=vacuum(i,j);off,width=prior(i,j,sl,st)
    q=h+off
    a=trbasis(setting(i)[0]);t=a(q)[:,0]
    threshold=.86 if rule=='dry'else .40 if rule!='loose'else .12
    z=(X>41)&(X<2007)&np.isfinite(f+e)&(e>0.)&(t>threshold)&(e<8.*s)
    if rule in ('left','right'):z&=X<1024 if rule=='left'else X>=1024
    f=f/med;e=e/(med*med)
    z&=(f<2.7+5.*np.sqrt(e))&(f>-.25-5.*np.sqrt(e))
    if z.sum()<340:return
    L=np.flatnonzero(z);u=U[L]
    sigma=.045 if rule!='clip' else .022
    bjd=float(M[i]['bjd']);bc=C*np.log1p(float(M[i]['bary'])/C)
    return dict(i=i,j=j,n=len(L),m='det',label=rule,t=T0,slit=off,width=width,bjd=bjd,bc=bc,
        obs=f[L],variance=np.maximum(e[L],.4*np.nanmedian(e)),w0=1./(np.maximum(e[L],.4*np.nanmedian(e))+sigma*sigma),
        l=q[L],u=u,flat=np.polynomial.chebyshev.chebvander(2.*u+1. if rule=='left' else 2.*u-1. if rule=='right' else u,8),
        disp=np.c_[np.ones(len(u)),u,u*u-.3333],idx=L)
def single(b,vrot,rule,sim=None):
    i,j=b['i'],b['j'];tt=b['t']
    y=b['obs'];s=b['w0'];m=float(M[i]['snr'])
    zp=tempstar(name(i))[-1]
    b0=zp
    sigma=3.65 if setting(i)[0]=='N' else 4.95
    if rule=='equal':sigma=4.35
    # Compute an initial point-spread function for the current epoch.
    S=model(tt,vrot,sigma)
    G=trbasis(setting(i)[0])
    B=b['disp'];X=b['flat'];u=b['u'];q=b['l']
    y0=z=G(q);zt=G(q,1);bc=b['bc']
    # Optional parametric reconstruction used to check zero/known motion.
    if sim is not None:
        vtrue,template,width,eps=sim
        ztrue=model(template,width,sigma)
        rtrue=ztrue(q+bc-vtrue)
        y=(1.+rtrue)*z[:,0]*(1.+.12*u-.22*u*u)+eps*np.sqrt(b['variance'])
    # The detector and template approximations enter as separate directions.
    # Profiling their linear coefficients in the same system as the velocity
    # propagates the loss of information where telluric features overlap.
    w=s.copy()
    nst=4 if rule!='constant' else 1
    d=np.zeros(3);dx=0.;a=np.zeros(nst)
    rv=b0
    priorW=np.array([b['width'],.68,.48])
    if rule=='free':priorW*=4.
    if rule=='fixed':priorW*=.025
    Q=np.zeros(3)
    for it in range(12):
        if it:
            z=G(q+B@d);zt=G(q+B@d,1)
        z0=z[:,0];R=z[:,1:]
        l=q+B@d+bc-rv
        g=S(l);dg=S(l,1)
        m0=z0[:,None]*X
        m1=R
        m2=g[:,None]*m0[:,:nst]
        M1=np.c_[m0,m1,m2,zt[:,0]*u*u*u]
        k=M1.shape[1]
        ridge=np.r_[[1.e-7],np.full(8,.35),np.full(6,.035),[.15,.1],np.full(nst,.8),4.]
        H=M1.T*w
        coef=np.linalg.solve(H@M1+np.diag(ridge),H@y)
        f=M1@coef;res=y-f;am=coef[17:17+nst]
        flux=X[:,:nst]@am
        # The stellar residual changes sign relative to fixed features when
        # the stellar velocity changes. Positive rv is a redshift.
        dv=-z0*dg*flux
        wl=zt[:,0]*(X@coef[:9]+g*flux)+zt[:,1:]@coef[9:17]-dv
        A=np.c_[M1,wl[:,None]*B,dv]
        U0=A.T*w
        r=np.r_[ridge,priorW**-2,0.]
        try:
            V=np.linalg.inv(U0@A+np.diag(r))
        except np.linalg.LinAlgError:return
        if V[-1,-1]<=0:return
        step=V@(U0@res-r*np.r_[coef,d,0.])
        scatter=np.median(abs(res*np.sqrt(s)))/.67449
        w=s/(1.+s*res**2/(16.*max(scatter,1.)**2))
        tau=(res*w)@res
        bsd=np.sqrt(V[-1,-1])*max(1.,scatter)
        snr=am[0]/np.sqrt(V[17,17])/max(1.,scatter)
        dx=step[-1]
        dw=step[-4:-1]
        if it>=4 and (max(abs(dx),max(abs(dw)))<.002 or snr<.35):break
        if it<11:
            d+=np.clip(dw,-1.5,1.5);rv+=np.clip(dx,-3.,3.)
            if abs(rv-zp)>19:return
    if snr<1. or abs(dx)>2.5 or bsd>10 or not np.isfinite(rv+bsd):return
    # Influence-function contributions of broad sections for diagnostics.
    vec=V[-1]@U0
    seg=b['idx']//256
    pieces=np.bincount(seg,weights=vec*res,minlength=8)
    vals=dict(i=i,j=j,m=name(i),label=rule,t=tt,bjd=b['bjd'],setting=setting(i),slit=b['slit'],width=b['width'],bc=bc,
        n=b['n'],vsini=vrot,rv=rv,err=bsd,quality=snr,scatter=scatter,rms=np.sqrt(tau/b['n']),d0=d[0],d1=d[1],d2=d[2],
        it=it+1,step=dx,norm=am[0],chi=tau,emp=np.linalg.norm(pieces),
        **{'block'+str(k):x for k,x in enumerate(pieces)})
    return vals
def run(pref,tag,ids,what):
    RES.mkdir(exist_ok=True)
    sl,st=calibration(pref)
    rows=[]
    for i in ids:
        if not sample(i)or i not in sl:continue
        q=name(i);T,v0,rv=tempstar(q)
        f,v,d=get(i,('flux','var','aperture'))
        for rule in what.split(','):
            t0=T
            if rule=='cool':t0=1800 if T<=2200 else 3500
            if rule=='same':t0=2200
            if rule=='vary':
                vs=[3.,7.,12.,15.,20.,25.,32.,40.]
            else:vs=[v0]
            z=[]
            for j in range(9):
                b=basis(i,j,sl,st,d[j] if rule=='aperture'else f[j],v[j],rv,t0,rule)
                if b is None:continue
                for vrot in vs:
                    a=single(b,vrot,rule)
                    if a is not None:z.append(a)
            rows+=z
            good=[p for p in z if p['j']>=6]
            if not good:print(i,rule,'no CO',flush=True);continue
            x=np.array([p['rv']for p in good]);w=np.array([1./p['err']**2 for p in good])
            print(i,rule,len(z),round(x@w/w.sum(),3),round(w.sum()**-.5,3),np.round(x[:4],2),flush=True)
    if rows:save(RES/(tag+'.csv'),rows)
if __name__=='__main__':
    a,b=map(int,sys.argv[2:4])
    run('com_' if a>=76 else '',sys.argv[1],range(a,b),sys.argv[4])
