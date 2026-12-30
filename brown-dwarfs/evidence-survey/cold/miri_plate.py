"""Determine the two-dimensional relative position independently of a trajectory.

Calibrate a similarity transform on field stars, with optional shear. Propagate its
covariance to B minus A. The fitted translation cancels in the held-out quantity.
"""
from miri04 import *
def measure(i,loc):
    return np.median([[float(r['x']),float(r['y'])]for r in loc if r['body']==i],axis=0)
def frame_map(p,mode):
    x,y=p.T/50000.
    q=np.zeros_like(x);e=np.ones_like(x)
    return np.stack([np.column_stack([e,q,x,-y,x,y]),np.column_stack([q,e,y,x,-y,x])],axis=1)[:,:,:mode]
def calib(z,products):
    name=files[z]
    with fits.open(products/'STDGDC_MIRI_F1000W.fits',memmap=False)as h:
        gdc=[h[i].data.astype(float)for i in (1,2)]
    ps=fits.getdata(products/'STDPSF_MIRI_F1000W.fits').astype(float)
    with fits.open(products/name,memmap=False)as f:d=Data(f,z,gdc,ps)
    d.solve()
    q=[r for r in rd(OUT/'miri_field.csv')if int(r['date'])==z and float(r['snr'])>=7. and float(r['ruwe'] or 2.)<1.35]
    c=[r for r in rd(OUT/'miri_centres.csv')if int(r['date'])==z]
    def xy(r):return np.array([float(r['x']),float(r['y'])])
    pts=np.vstack([xy(v)for v in q]+[measure(s,c)for s in 'AB'])
    pos=np.array([[float(r['e0']),float(r['n0'])]for r in q])
    cov=[]
    for r in q:
        x,y,rho=[float(r[k])for k in ('dx','dy','cxy')]
        zoom=np.array([[x*x,rho*x*y],[rho*x*y,y*y]])
        cov.append(d.rot.T@zoom@d.rot*(d.platescale**2)+np.eye(2)*4.**2)
    W=np.linalg.inv(cov);rows=[];out=[]
    for output,atlas in [('gdc',d.corrected(pts)@d.rot*d.platescale),('sip',d.sky(pts))]:
        p=atlas-atlas[-2];b=p[-1];error=pos-p[:-2]
        for tag,free in [('rigid',4),('scale',4),('affine',6),('flat',4)]:
            A=frame_map(p,free);B=A[:-2];R=A[-1]-A[-2]
            # 40 mas at 50 arcsec gives an orientation width of 0.046 deg.
            # "rigid" keeps the external scale to 100 ppm, "flat" fits both
            # scale and rotation with effectively uninformative priors.
            w=5. if tag=='rigid'else (20000. if tag=='flat'else 55.)
            pri=np.array([5.e5,5.e5,w,20000. if tag=='flat'else 40.,20.,20.])[:free]
            def fit(j):
                w=W.copy()
                if j>=0:w[j]=0.
                C=np.einsum('bki,bkj->bij',B,w).transpose(1,0,2).reshape(free,-1)
                V=np.linalg.inv(C@B.reshape(-1,free)+np.diag(pri**-2.))
                par=V@C@error.ravel()
                resid=error-B@par
                return par,V,resid,b+R@par
            a,V,err,x=fit(-1)
            # Internal measurement floors for wings and imperfect point spread functions.
            # Marginalized field calibration dominates the core precision.
            E=R@V@R.T+np.eye(2)*(6. if z==0 else 23.)**2
            chi=sum(v@w@v for v,w in zip(err,W));zeta=[];jump=[]
            for j,r in enumerate(q):
                ai,Vi,ei,xi=fit(j);dc=ei[j]
                T=cov[j]+B[j]@Vi@B[j].T
                zeta.append(np.sqrt(dc@np.linalg.solve(T,dc)));jump.append(np.linalg.norm(xi-x))
                out.append(dict(date=z,atlas=output,model=tag,source=r['sid'],dE=dc[0],dN=dc[1],z=zeta[-1],
                   east=xi[0],north=xi[1],change=jump[-1],snr=r['snr']))
            rows.append(dict(date=z,atlas=output,model=tag,mjd=d.date[0],t=d.date[1],pfE=d.date[2],pfN=d.date[3],n=len(q),
                east=x[0],north=x[1],se=np.sqrt(E[0,0]),sn=np.sqrt(E[1,1]),cov=E[0,1],sep=np.linalg.norm(x),pa=np.arctan2(*x)*180./np.pi%360.,
                chi=chi,loo=np.max(zeta),jack=np.max(jump),scale=1.+a[2]/50000.,angle=a[3]/50000.))
            print(z,len(q),output,tag,np.round(x,2),np.round(np.sqrt(np.diag(E)),2),round(chi,1),round(max(zeta),2),round(max(jump),2),flush=True)
    return rows,out
def main(path):
    a=[];b=[]
    for z in (0,1):
        rows,x=calib(z,path);a+=rows;b+=x
    save(OUT/'miri_plate.csv',a);save(OUT/'miri_leave.csv',b)
if __name__=='__main__':main(Path(sys.argv[1]))
