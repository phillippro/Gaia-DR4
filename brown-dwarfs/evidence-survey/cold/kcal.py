"""Stationary wavelength reference from the A-star exposures for each night and nod."""
from keck_wave import *
M=meta()
def setting(i):
    m=int(float(M[i]['mjd']));return {60567:'S',60637:'N',60744:'M'}[m]+M[i]['nod']
sets=['NA','NB','MA','MB','SA','SB']
# Starting values from the 256-row segment correlations, prior to any
# velocity fit. Similarity of order*m constrains aliases of the CO2 bands.
def coarse(i,j):
    a=setting(i)
    night=0 if a[0]=='N'else (-231. if a[0]=='M'else -190.)
    mid=[772,701,632,570,502,446,398,352,325][j]+night
    off=[-7.,-4.,-2.,-4.,1.,1.,-1.,-2.,-10.][j]+(-4. if night!=0 else 0.)
    sl=[33.,24.,16.,10.,2.,-2.,-4.,-4.,-3.][j]+(-4. if night!=0 else 0.)
    return np.array([C*np.log(762500./(39-j)/22000.)+mid+off,-2.885*1024.+sl,55.,12.,0.])
U5=np.polynomial.polynomial.polyvander(U,4)
@lru_cache(None)
def temp(sig,amp=.5):
    w,b,c=atm()
    f=np.exp(-amp*np.maximum(np.sinh(b[0]),0.))
    a=gaussian_filter1d(f,sig/np.mean(np.diff(w)))
    return CubicSpline(w,high(a,12.,None))
def refine(i,j,a,f,r,limit=70.,start=True):
    # Window-by-window, allow local variations in absorption depth.
    # A wide initial scan is only required in the initial calibration.
    y=U5@a
    med=np.nanmedian(f)
    g=pre_h(f)
    S=temp(3.0 if setting(i)[0]=='N'else 4.)
    g=np.where((X>=26)&(X<2024),g,0.)
    ok=np.isfinite(f)&(f<3.*med)&(f>-.3*med)
    W=np.where(ok,1./(np.nan_to_num(r)+(.03*med)**2),0.)
    W=np.clip(W/max(1.e-20,np.median(W[ok])),0.,3.)
    width=16 if start else 8
    ph=np.arange(-limit,limit+.5,1.)
    grid=S(y[None,:]+ph[:,None])
    def su(z):return z.reshape(-1,width,len(y)//width).sum(-1)
    def cc(d):
        h=su(W*d*g)
        return h/np.sqrt((su(W*d**2)+1.e-11)*(su(W*g*g)+1.e-11))
    corr=cc(grid)
    pw=(39.-5.*(np.abs(np.arange(width)-(width-1)/2)<width/4))if start else 8.
    priors=np.minimum(.70,np.abs(ph[:,None]/pw)**2*.17)
    l=np.argmax(corr-priors,axis=0)
    w=ph[l];ip=np.arange(width);val=corr[l,ip]
    # A central high-pass correlation independently sets the offset
    # when this order is too transparent to constrain all five terms.
    p=(np.sum(grid*(W*g),axis=1)/np.sqrt(grid**2@W+1.e-10))
    score=p/np.sqrt(np.dot(W,g*g)+1.e-10)
    mode=ph[np.argmax(score)]
    A=U5.reshape(width,len(U)//width,-1).mean(1)
    old=a.copy()
    if start:
        R=np.diag(np.array([18.,18.,12.,8.,5.])**-2)
        c=np.zeros(5)
        for step in [21.,10.,5.,3.]:
            weight=(np.clip(val-.2,0.,1.)/.5)**2/(2.5**2+((w-A@c)*2.5/step)**2)
            c=np.linalg.solve(A.T*weight@A+R,A.T@(w*weight))
        a=old+c
    else:
        a=old.copy()
        if score.max()>.12:a[0]+=mode
    qout=[]
    for scale in (6.,3.,2.,1.):
        H=temp(round(np.sqrt((3. if setting(i)[0]=='N'else 4.)**2+scale**2),2))
        gg=gaussian_filter1d(g,scale/3.) if scale>1. else g
        for it in range(9):
            y=U5@a
            z=H(y);zp=H(y,1)
            zr=z.reshape(width,-1);g2=gg.reshape(width,-1);dW=W.reshape(width,-1)
            amp=(zr*g2*dW).sum(1)/np.maximum((zr*zr*dW).sum(1),1.e-10)
            amp=np.repeat(np.clip(amp,.12,4.),len(g)//width)
            A=(zp*amp)[:,None]*U5
            rr=gg-z*amp
            q=W/(1.+(rr/(.20 if scale>2. else .12))**2)
            R=np.diag((np.array([24.,26.,21.,12.,7.]) if start else np.array([12.,5.,3.,1.,.6]))**-2)*.105**2
            step=np.linalg.solve(A.T*q@A+R,A.T@(q*rr)+R@(old-a))
            a+=step/max(1.,max(abs(U5@step))/6.)
            if np.max(abs(step))<.002:break
    cc0=cc(S(U5@a))
    cc1=np.nansum(S(U5@a)*g*W)/np.sqrt(np.nansum(S(U5@a)**2*W)*np.dot(W,g*g)+1.e-14)
    return a,float(cc1),np.nanmedian(cc0),float(np.mean(cc0>.45)),mode
def calc(ids):
    rows=[]
    for i in ids:
        f,v=get(i)
        for j in range(9):
            a=coarse(i,j)
            w,r,m,b,off=refine(i,j,a,f[j],v[j])
            print(i,j,round(r,2),round(m,2),round(b,2),np.round(w-a,2),flush=True)
            rows.append(dict(i=i,j=j,setup=setting(i),quality=r,tile=m,coverage=b,shift=off,**dict(zip('ABCDE',w))))
    save(N/'anchors.csv',rows)
def allcal():
    x=rd(N/'anchors.csv')
    z={}
    for a in x:z[int(a['i']),int(a['j'])]=np.array([float(a[n])for n in 'ABCDE'])
    results=[]
    for i in (56,57,58,59,60,61,62,63,64,65,66,67,68,69):
        f,v=get(i)
        for j in range(9):
            k=dict(NA=56,NB=62,SA=69,SB=69,MA=64,MB=65)[setting(i)]
            a=z[k,j].copy();w,r,m,b,off=refine(i,j,a,f[j],v[j],limit=20.,start=False)
            print(i,j,round(r,2),round(m,2),round(b,2),np.round(w-a,2),flush=True)
            results.append(dict(i=i,j=j,setup=setting(i),quality=r,tile=m,coverage=b,shift=off,**dict(zip('ABCDE',w))))
    save(N/'cal.csv',results)
if __name__=='__main__':
    if sys.argv[1]=='start':calc([56,62,64,65,69])
    elif sys.argv[1]=='all':allcal()
