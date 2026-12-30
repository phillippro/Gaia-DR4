"""PSF extraction and flux mixing in the simultaneous Campaign 2 stamps.

Use a Kepler response function sampled on the original pixels. Allow
pointing and background to change at each cadence. This is an absolute
flux diagnostic only, before removing the pointing-dependent residual.
"""
from select_list import *
import numpy as np
from scipy.ndimage import map_coordinates,spline_filter,gaussian_filter
import os,sys
from scipy.stats import spearmanr
K=P/'upper';SP=K/'pixels';TEMP=P.parent/'outputs'/'uk2'
def data():
    with np.load(K/'frames.npz')as f:return {k:(f[k].astype(float) if f[k].dtype.kind=='f'else f[k])for k in f.files}
def mad(x,axis=None):
    return 1.4826*np.nanmedian(abs(x-np.nanmedian(x,axis=axis,keepdims=True)),axis=axis)
class Response:
    def __init__(self,method='tri'):
        with np.load(K/'psf.npz')as f:z=f['centre'if method=='centre'else 'tri'].astype(float)
        if method=='blur':z=gaussian_filter(z,4.)
        if method=='flip':z=z[::-1,::-1]
        if method=='mirror':z=z[:,::-1]
        self.a=spline_filter(z)
        b,c=np.gradient(z,.02)
        self.b=spline_filter(b);self.c=spline_filter(c)
    def at(self,x,y,deriv=False):
        coords=[y*50.+274.5,x*50.+274.5]
        g=lambda h:map_coordinates(h,coords,prefilter=False,order=3,mode='constant')
        if deriv:return g(self.a),-g(self.c),-g(self.b)
        return g(self.a)
def weight(sd,p,model):
    # The PRF model cannot be trusted at the fractional precision of
    # bright core counts. Include a pixel floor for position estimates.
    return np.hypot(sd,np.hypot(2.,abs(p)*(.01 if model=='exact'else .05)))
def fit(data,model):
    pr=Response(model)
    d=data;x=d['x'];y=d['y'];F=d['F'];sd=d['sd'];n=len(F)
    A=d['A'];delta=d['delta']
    pos=d['pos'];good=d['good']
    sky=np.median(F[:,np.hypot(x-A[0],y-A[1])>3.85],axis=1)
    f=F-sky[:,None];h=np.sum(f,axis=1)
    start=f@np.stack([x,y]).T/h[:,None]
    tilt=np.median(start[good]-A-pos[good],axis=0)
    p0=np.where(np.isfinite(pos),A+pos,start-tilt)
    t0=np.median(start[good]-p0[good],axis=0)
    c=np.c_[h,h*.004,p0+t0,sky,np.zeros((n,2))]
    # A separate contrast and full background plane in each image.
    plane=np.stack([np.ones(len(x)),x-A[0],y-A[1]],axis=1)
    limit=np.array([3.e4,3.e3,.22,.22,90.,25.,25.])
    for j in range(16):
        xx=x[None,:]-c[:,2,None];yy=y[None,:]-c[:,3,None]
        a,ax,ay=pr.at(xx,yy,True)
        b,bx,by=pr.at(xx-delta[0],yy-delta[1],True)
        expected=a*c[:,0,None]+b*c[:,1,None]+c[:,4:]@plane.T
        residual=F-expected
        px=a*c[:,0,None]+b*c[:,1,None]
        err=weight(sd,np.maximum(abs(f),abs(px)),model)
        if j>2:err=err*np.sqrt(np.hypot(1.,residual/(err*2.5)))
        D=np.stack([a,b,ax*c[:,0,None]+bx*c[:,1,None],ay*c[:,0,None]+by*c[:,1,None]],axis=2)
        X=np.concatenate((D,np.broadcast_to(plane,(n,)+plane.shape)),axis=2)/err[:,:,None]
        H=X.transpose(0,2,1);C=np.linalg.inv(H@X)
        inc=((C@H)@(residual/err)[:,:,None])[:,:,0]
        if j<15:
            c+=np.clip(inc,-limit,limit)*(.74 if j<6 else .56)
            c[:,0]=np.clip(c[:,0],4.e4,2.e5)
            c[:,1]=np.clip(c[:,1],-1.4e4,1.4e4)
            c[:,2:4]=np.clip(c[:,2:4],p0-.85,p0+.85)
    # Estimate which source's flux is in the B-labelled aperture.
    Ap=d['mB']
    a_in=a[:,Ap].sum(1)*c[:,0];b_in=b[:,Ap].sum(1)*c[:,1]
    btr=b[:,Ap].sum(1)
    cost=np.sqrt(np.mean((residual/err)**2,axis=1))
    chol=C@H/err[:,None,:]
    assert np.max(abs((chol@(X*err[:,:,None]))-np.eye(X.shape[2])))<1.e-4
    check=(chol@b[:,:,None])[:,1,0]
    assert max(abs(check-1.))<1.e-7
    val=dict(A=c[:,0],B=c[:,1],x=c[:,2],y=c[:,3],sky=c[:,4],slope=c[:,5],rise=c[:,6],
        tiltA=c[:,2]-p0[:,0],tiltB=c[:,3]-p0[:,1],rms=cost,snrB=np.sqrt(C[:,1,1]),
        grad=np.linalg.norm(inc[:,2:4],axis=1),ratio=c[:,1]/c[:,0],SAP=F[:,Ap].sum(1),
        AF=a_in,BF=b_in,fracA=a_in/F[:,Ap].sum(1),thrB=btr,thrA=a[:,Ap].sum(1),
        predA=a_in+b_in+(c[:,4:]@plane.T)[:,Ap].sum(1),
        lost=(F-expected)[:,Ap].sum(1),photErr=np.sqrt(np.sum((chol[:,1,:]*sd)**2,axis=1)))
    h=dict(method=model,check=max(abs(check-1.)))
    for k,v in val.items():
        for w,p in zip(('05','50','95'),np.quantile(v[good],[.05,.5,.95])):h[k+w]=p
        h[k+'mad']=mad(v[good])
    h['B_roll']=spearmanr(c[good,1],c[good,3]).statistic
    h['SAP_roll']=spearmanr(val['SAP'][good],c[good,3]).statistic
    h['SAP_model']=spearmanr(val['SAP'][good],a_in[good]).statistic
    print(model,n,*[round(h[k],4)for k in ['A50','B50','Bmad','rms50','tiltA50','tiltB50','fracA50','thrB50','lost50','B_roll','SAP_roll','SAP_model']],flush=True)
    SP.mkdir(exist_ok=True);TEMP.mkdir(exist_ok=True,parents=True)
    save(SP/f'psf_{model}.csv',[h])
    np.savez_compressed(TEMP/f'pos_{model}.npz',c=c,pred=expected,res=residual,diag=chol,PA=a,PB=b,cost=cost,
               H=D[:, :,2:],**val)
if __name__=='__main__':
    code=sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    fit(data(),code)
