"""Linear per-image photometry of close pairs using TESS pixel responses.

Use the Gaia positions at each sector. Learn a small common translation,
scale and shear from a median image. Allow the brightness of each target
and selected field stars to vary in each exposure. Background, pointing
and image derivatives are nuisances fitted on each exposure. Evaluate
identifiability and cross-talk before doing any period searches.
"""
from select_list import *
from scipy.ndimage import map_coordinates,spline_filter
from scipy.optimize import least_squares
from scipy.linalg import qr
import numpy as np,os,sys
OUT=P/'ffi';WORK=OUT/'light'
Y,X=np.indices((11,11)).reshape(2,121)
V=np.c_[X-5.,Y-5.]/5.
SKY=np.column_stack([np.ones(121),V])
def response(p,xy,z):
    dx,dy,wx,wy,sh=z
    x,y=xy.T
    rx=X[None]-x[:,None]-dx
    ry=Y[None]-y[:,None]-dy
    A=np.array([[1.-wx,-sh],[-sh,1.-wy]])
    a=map_coordinates(p,[58.+9.*(A[1,1]*ry+A[1,0]*rx),58.+9.*(A[0,0]*rx+A[0,1]*ry)],order=3,mode='constant',prefilter=False)
    return a.T*np.linalg.det(A)
def mad(x,axis=0):
    return 1.4826*np.median(np.abs(x-np.median(x,axis=axis,keepdims=True)),axis=axis)
def projector(H,s):
    G=H/s[:,None]
    d=np.linalg.norm(G,axis=0)
    B=G/d
    u,v,w=np.linalg.svd(B,full_matrices=False)
    assert min(v)>1.e-6,min(v)
    R=((w.T/d[:,None])/v)@u.T/s
    test=np.max(abs(R@H-np.eye(len(R))))
    assert test<1.e-5,test
    return R,min(v),test
class Field:
    def __init__(self,key,sec):
        self.key=key;self.sec=sec;self.tag=tag=f'{key}_{sec}'
        with np.load(OUT/f'{tag}.npz')as d:
            self.t=t=d['time'];self.dt=float(d['dt'])
            self.y=y=d['y'].reshape(len(t),-1).astype(float);self.e=e=d['e'].reshape(len(t),-1).astype(float)
            xy=d['xy']
        cat=[r for r in rd(OUT/f'{key}_source_map.csv')if int(r['sector'])==sec]
        assert len(cat)==len(xy)
        with np.load(OUT/f'{key}_response.npz')as d:
            self.prf=spline_filter(d[str(sec)],order=3)
        # The close, resolved pair on A of J2325 is represented by one
        # unresolved component at TESS resolution. Do not count both Gaia
        # broad-band entries as two independent full fluxes.
        self.coord0=xy.copy()
        m=np.array([float(r['phot_rp_mean_mag']or float(r['phot_g_mean_mag']or 21.)-.85)for r in cat])
        ok=np.array([r['role']!='A2'for r in cat])&(np.max(abs(xy-5.),axis=1)<7.7)
        v=np.flatnonzero(ok)
        self.xy=xy[v];self.cat=[cat[i]for i in v];self.rp=m[v]
        self.proxy=10.**(.4*(20.35-self.rp))
        assert all(self.cat[i]['role']=='AB'[i]for i in range(2))
        self.C=next(i for i in range(2,len(v))if self.cat[i]['source_id']=='1938529541978912768')if key=='w30'else (
            next(i for i in range(2,len(v))if self.cat[i]['source_id']=='1566379108337310976')if key=='w33'else 2)
        self.M=np.median(y,axis=0)
        self.d=y-self.M
        self.mederr=np.median(e,axis=0)
        g=self.model(np.zeros(5))
        self.pre=g
        self.f=self.proxy.copy()
        self.eff=np.maximum(0.,g.max(0))*self.f
        # A position is always included even when the catalogue
        # brightness is a poor predictor of the red-band throughput.
        q=np.argsort(-self.eff)
        ids=list(dict.fromkeys([0,1,self.C]+[i for i in q if self.eff[i]>1.2]))
        self.use=ids[:26]
        self.live=list(dict.fromkeys([0,1,self.C]+[i for i in q if self.eff[i]>7.]))[:12]
        for col in [0,1,self.C]:
            assert g[:,col].sum()>.66,(self.tag,col,g[:,col].sum())
        self.calibrate()
    def model(self,z):return response(self.prf,self.xy,z)
    def calibrate(self):
        x=self.use;t=self.proxy[x];M=self.M
        low=np.percentile(M,10.)
        sig=np.maximum(.3,.08*self.mederr)+.023*np.maximum(M-low,0.)
        def scene(z,full=False):
            a=z[:5];f=self.proxy.copy()
            f[x]=t*np.exp(z[5:5+len(x)])
            sky=SKY@z[-3:]
            K=self.model(a)
            m=K@f+sky
            if full:return a,K,f,m,sky
            return np.r_[(m-M)/sig,a/np.array([.3,.3,.06,.06,.03]),z[5:5+len(x)]/.47]
        z=np.r_[np.zeros(5+len(x)),low,0.,0.]
        D=np.r_[.76,.76,.11,.11,.06,np.full(len(x),1.1),np.full(3,10000.)]
        def derivative(v):
            a,K,f,m,sky=scene(v,True)
            h=1.e-4
            C=np.column_stack([((self.model(a+d)-self.model(a-d))@f)/(2.*h)for d in np.eye(5)*h])
            B=np.column_stack([C,K[:,x]*f[x],SKY])/sig[:,None]
            extra=np.diag(1./np.r_[.3,.3,.06,.06,.03,np.full(len(x),.47)])
            return np.vstack([B,np.c_[extra,np.zeros((len(extra),3))]])
        r=least_squares(scene,z,jac=derivative,x_scale='jac',bounds=(-D,D),loss='soft_l1',max_nfev=65,ftol=1.e-6)
        self.z,self.H,self.flux,self.pred,self.sky=scene(r.x,True)
        self.niter=r.nfev;self.status=r.status;self.resid=M-self.pred
        self.fit=np.linalg.norm(self.resid)/np.linalg.norm(M-self.sky)
        self.top=np.max(abs(self.resid))
    def deriv(self,z):
        # Differentiate the common field response in x, y, sharpness
        # and ellipticity at the measured total brightness.
        h=.002
        return np.stack([(self.model(z+d)-self.model(z-d))@self.flux/(2.*h) for d in np.eye(5)*h],1)
    def extract(self,case):
        z=self.z.copy()
        if case=='grid':z[2:]=0.
        H=self.model(z)
        if case=='image':
            # An alternate A template includes the residual between the
            # median image and the fitted field, tapered at two pixels.
            w=np.exp(-np.sum((np.c_[X,Y]-self.xy[0]-z[:2])**2,1)/4.)
            H[:,0]+=w*self.resid/self.flux[0]
        der=self.deriv(z)
        if case=='broad':
            h=.008
            der=np.column_stack([der]+[((self.model(z+d)+self.model(z-d)-2.*H)@self.flux)/h**2 for d in np.eye(5)[:2]*h])
        if case=='split':
            der=np.column_stack([der]+[(self.model(z+d)-self.model(z-d))[:,0]/.004 for d in np.eye(5)[:2]*.002])
        if case in ('grid','image','basic'):der=der[:,:2]
        live=self.live
        if case=='few':live=[0,1,self.C]
        ix=np.arange(len(live))
        A=np.column_stack([H[:,live],SKY,der])
        if case=='curved':A=np.column_stack([A,V**2,V[:,0]*V[:,1]])
        s=self.mederr
        # Estimate a fixed excess error per pixel. Use adjacent
        # differences of the fitted residual, not the raw light curve.
        for i in range(2):
            R,sv,test=projector(A,s)
            delta=self.d@R.T
            raw=self.d-delta@A.T
            if i==0:
                excess=mad(np.diff(raw,axis=0))/np.sqrt(2.)
                s=np.maximum(self.mederr,excess)
        n=len(live);u=delta[:,n:]
        sky=u[:,0];dx=u[:,3];dy=u[:,4]
        # Estimate the formal covariance using only the diagonal
        # detector scale. Time-domain tests also retain the red noise.
        B=R[:3];cov=(s**2*B)@B.T
        sigma=np.sqrt(np.diag(cov))
        v=np.sqrt(self.e**2@(B**2).T)
        corr=cov/(sigma[:,None]*sigma)
        quality=np.sqrt(np.mean((raw/s)**2,axis=1))
        vars0=np.c_[dx,dy,u[:,:3],quality,np.log(v[:,0])]
        dev=abs(vars0-np.median(vars0,axis=0))/np.maximum(mad(vars0),1.e-9)
        keep=(dev.max(1)<9.)&(np.hypot(dx,dy)<.19)&(quality<max(6.,7.*np.median(quality)))
        recent=delta[keep,:3]
        assert sum(keep)>len(keep)*.43,(self.tag,case,sum(keep),np.percentile(dev.max(1),[5,25,50,75]))
        scale=mad(recent)
        noise=mad(np.diff(recent,axis=0))/np.sqrt(2.)
        common=(delta[:,[0,1,2]]-np.median(recent,axis=0))/scale
        good=keep&(abs(common).max(1)<15.)
        # Keep transfer coefficients for alternative image profiles.
        # Include the dominant nearby field star and the central pair.
        actual=self.H.copy()
        emp=actual.copy()
        w=np.exp(-np.sum((np.c_[X,Y]-self.xy[0]-self.z[:2])**2,1)/4.)
        emp[:,0]+=w*self.resid/self.flux[0]
        alt=[('fitted',actual),('native',self.model(np.r_[self.z[:2],0.,0.,0.])),('image',emp)]
        for j in range(2):
            for sign in [-1.,1.]:
                alt.append(('axis%d_%d'%(j,sign),self.model(self.z+.035*sign*np.eye(5)[j])))
        lab=dict(key=self.key,sector=self.sec,case=case)
        trans=[]
        for name,mat in alt:
            for tag,i in zip(('A','B','C'),(0,1,self.C)):
                r=B@mat[:,i]
                trans.append(dict(**lab,response=name,input=tag,A=r[0],B=r[1],C=r[2]))
        # Spatially uniform blank samples retain independent tests.
        d=dict(**lab,n=len(keep),kept=sum(keep),core=sum(good),first=self.t[0],last=self.t[-1],dt=self.dt*86400,stars=n,
           nsource=len(self.cat),x=self.z[0],y=self.z[1],sx=self.z[2],sy=self.z[3],shear=self.z[4],fit=self.fit,peak=self.top,
           status=self.status,iters=self.niter,rank=len(A.T),singular=sv,check=test,jitter=np.median(quality),
           AB=corr[0,1],AC=corr[0,2],BC=corr[1,2])
        for i,(tag,j)in enumerate(zip('ABC',(0,1,self.C))):
            for k,a in dict(f=self.flux[j],grid=self.proxy[j],sigma=sigma[i],scatter=scale[i],diff=noise[i],rp=self.rp[j],id=self.cat[j]['source_id']).items():d[tag+'_'+k]=a
        u=dict(time=self.t,dt=self.dt,index=np.arange(len(keep)),y=delta[:,:3],err=v,keep=keep,good=good,
               comp=delta[:,3:n],p=vars0,w=R[:3],cov=cov,H=A,s=s,fr=self.flux[[0,1,self.C]])
        return d,u,trans

def release(key,sec,cases):
    a=Field(key,sec);rows=[];trans=[]
    WORK.mkdir(exist_ok=True)
    stem=f'{key}_{sec}'
    np.savez_compressed(WORK/f'scene_{stem}.npz',M=a.M,fitted=a.pred,sky=a.sky,res=a.resid,shape=a.z,
                        flux=a.flux,pos=a.xy,stars=a.live,original=a.proxy,profile=a.H,cidx=a.C)
    for case in cases:
        d,u,v=a.extract(case)
        print(stem,case,*[round(d[k],4)for k in ('kept','status','x','y','fit','singular','AB','A_f','A_scatter','B_f','B_scatter')],flush=True)
        np.savez_compressed(WORK/f'flux_{stem}_{case}.npz',**u)
        rows.append(d);trans+=v
    save(WORK/f'fit_{stem}.csv',rows);save(WORK/f'transfer_{stem}.csv',trans)
if __name__=='__main__':
    cases=sys.argv[1].split(',')
    for item in sys.argv[2:]:
        k,_,s=item.partition(':')
        for v in ([int(s)]if s else [int(r['sector']) for r in rd(OUT/f'{k}_downloads.csv')]):
            release(k,v,cases)
