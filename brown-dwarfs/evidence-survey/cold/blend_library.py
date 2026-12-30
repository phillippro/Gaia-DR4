"""Fast two-star likelihood for individual Gaia RVS epoch spectra.

Work in the supplied barycentric wavelength grid. The comparison-star
library already includes Gaia's instrumental profile. Compress only
after applying each mask and projecting its nuisance continuum. Tabulate
the cross term of the two stellar spectra as well as both auto terms.
"""
from rvs_pixel import P,F,S,W,rd,save,data,pieces,noise,prep,design,template,margin
from scipy.ndimage import spline_filter,map_coordinates
from scipy.special import logsumexp
import numpy as np
from collections import defaultdict
from types import SimpleNamespace
import sys,os
class Library:
    def __init__(self,key,pair,mask='all',weight='main',vis='clean',step=1.,extent=168.):
        r1,h1,r2,h2=pair.split('_')
        self.pair=pair
        self.refs=(r1,r2);self.h=float(h1),float(h2)
        self.key=key;self.mask=mask;self.weight=weight;self.vis=vis
        self.meta=dict(key=key,pair=pair,mask=mask,weight=weight,vis=vis,step=step)
        R,y,e,m=data(key,vis)
        self.rows=R;self.n=len(R)
        stats=prep(y,e,m)
        s,rho=noise(weight,stats)
        self.rho=rho;self.scale=s
        self.y=y;self.m=m;self.t=np.array([float(v['day'])for v in R])
        self.V=V=np.arange(-extent,extent+.1*step,step);self.step=step
        self.Q=len(V)
        z1=template(r1,self.h[0],V)
        z2=template(r2,self.h[1],V)
        self.X=np.zeros((4,len(R),len(V)));self.H=[]
        self.label=lab=np.empty(len(R),dtype=int)
        groups=defaultdict(list)
        for i,v in enumerate(m):groups[v.tobytes()].append(i)
        self.groups=list(groups.values())
        for j,all0 in enumerate(self.groups):
            ix=np.asarray(all0);lab[ix]=j
            D=np.zeros((len(V),len(V)))
            for part in pieces(mask):
                I=m[ix[0]]&part
                rr=np.r_[0.,rho*(np.diff(np.where(I)[0])==1)]
                def wh(a):return (a[...,I]-rr*np.roll(a[...,I],1,axis=-1))/np.sqrt(1.-rr*rr)
                H=np.polynomial.legendre.legvander((W-858.)/12.,2 if mask.startswith('ca')or mask in ('red','blue','mid')else 4).T
                q=np.linalg.qr(wh(H).T)[0]
                def proj(u):
                    v=wh(u)
                    return v-(v@q)@q.T
                u,v=proj(z1),proj(z2)
                x=proj(y[ix])
                self.X[0,ix]+=x@u.T;self.X[1,ix]+=x@v.T
                self.X[2,ix]+=np.sum(u*u,1)
                self.X[3,ix]+=np.sum(v*v,1)
                D+=u@v.T
            self.H.append(spline_filter(D,order=3))
        self.H=np.stack(self.H)
        self.C=np.apply_along_axis(spline_filter,2,self.X)
        self.check=0.
    def components(self,i,u,v):
        # Cubic interpolation along velocity axes. Other axis labels
        # remain exact integers, so there is no interpolation over visits.
        shape=u.shape
        u=(u.ravel()-self.V[0])/self.step;v=(v.ravel()-self.V[0])/self.step
        j=np.broadcast_to(i,shape).ravel()
        assert min(np.min(u),np.min(v))>=2. and max(np.max(u),np.max(v))<=self.Q-3,(np.min(u),np.max(u),np.min(v),np.max(v))
        def cubic(x):
            k=x.astype(np.int64)
            d=x-k
            return k,[(1.-d)**3/6.,(4.-6.*d*d+3.*d**3)/6.,
                     (1.+3.*d+3.*d**2-3.*d**3)/6.,d**3/6.]
        k,wx=cubic(u);q,wy=cubic(v)
        a=np.zeros((5,len(u)))
        for h in range(4):
            x=k+h-1;y=q+h-1
            a[0]+=self.C[0,j,x]*wx[h];a[1]+=self.C[1,j,y]*wy[h]
            a[2]+=self.C[2,j,x]*wx[h];a[3]+=self.C[3,j,y]*wy[h]
        # Group the cross spectra without mixing fractional trial velocities.
        g=self.label[j]
        if len(self.H)==1:
            a[4]=map_coordinates(self.H[0],[u,v],order=3,prefilter=False)
        else:
            for t in range(len(self.H)):
                use=g==t
                if use.any():a[4,use]=map_coordinates(self.H[t],[u[use],v[use]],order=3,prefilter=False)
        return (a/self.scale[j]**2).reshape((5,)+shape)
    @staticmethod
    def join(coeff,f):
        d,e,b,c,g=coeff
        y=(1.-f)*d+f*e
        x=(1.-f)**2*b+f**2*c+2.*f*(1.-f)*g
        return y,x
    def exact(self,i,u,v,f):
        x=template(self.refs[0],self.h[0],np.array([u]))[0]
        z=template(self.refs[1],self.h[1],np.array([v]))[0]
        q=(1.-f)*x+f*z
        a=b=0.
        for p in pieces(self.mask):
            _,fun=design(self.y[i],self.m[i]&p,self.scale[i],self.rho,self.mask)
            m,t=fun(q[None])
            a+=m[0];b+=t[0]
        return a,b
    def test(self,seed=23143,N=96):
        rng=np.random.default_rng(seed)
        U,V=rng.uniform(-124.,124.,size=(2,N))
        ix=rng.integers(self.n,size=N);f=rng.uniform(.03,.97,size=N)
        c=self.components(ix,U,V)
        a,b=self.join(c,f)
        y,z=np.asarray([self.exact(i,u,v,r)for i,u,v,r in zip(ix,U,V,f)]).T
        self.check=np.max(abs(margin(a,b)-margin(y,z)))
        self.norm_err=np.max(abs(b-z))
        self.dot_err=np.max(abs(a-y))
        assert self.check<.005 and self.norm_err<.02 and self.dot_err<.02,(self.check,self.norm_err,self.dot_err)
        return self.check
    def table(self):
        return dict(**self.meta,epochs=self.n,frac=np.mean([r['frame']=='neighbour_times'for r in self.rows]),
            rho=self.rho,groups=len(self.groups),check=self.check,dot=self.dot_err,norm=self.norm_err,
            per_pixel=np.median([float(r['snr'])for r in self.rows]))
def grid(key):
    if key=='w33':
        return ['w21_6_gl752_18','gj406_6_gl752_18','w21_6_w21_18','gl752_6_gl752_6','w21_6_gl752_36','gj406_6_w21_18','gj406_6_gj406_6','gj406_6_gj406_18','gj406_6_w14_6','gj406_6_gl752_6','gj406_6_w27_6','gj406_6_w21_6']
    return ['w21_6_gj406_6','w21_6_w21_6','gj406_6_gj406_6','w21_18_gj406_6','w21_6_gj406_18','gl752_6_w21_6','gj406_18_gj406_6','gj406_6_gj406_18','gj406_6_w21_6','gj406_6_gl752_6','gj406_6_w14_6','gj406_6_w27_6']
def test(tag,idx,step):
    j,i=divmod(idx,2);key=('w33','w30')[i]
    pair=grid(key)[j]
    r=Library(key,pair,vis='all',step=step)
    r.test()
    col=r.table()
    print(col,flush=True)
    rows=[]
    v=np.arange(-135.,135.01,.5)
    fields={'all':np.ones(r.n,bool),'clean':np.array([u['keep']=='1'for u in r.rows])}
    c=r.components(np.arange(r.n)[None,:],np.broadcast_to(v[:,None],(len(v),r.n)),np.broadcast_to(v[:,None],(len(v),r.n)))
    for f in ([.6,.7,.8,1.,0.]if key=='w33'else [.2,.3,.4,1.,0.]):
        y,b=r.join(c,f)
        for choice,pick in fields.items():
            for kind,score in [('epoch',margin(y,b)),('shared',None)]:
                if kind=='shared':t=margin(y[:,pick].sum(1),b[:,pick].sum(1))
                else:t=score[:,pick].sum(1)
                w=np.exp(t-logsumexp(t))
                q=np.interp([.05,.16,.5,.84,.95],w.cumsum()-.5*w,v)
                row=dict(**col,visit=choice,n=pick.sum(),f=f,kind=kind,log=logsumexp(t)-np.log(len(t)),maximum=t.max(),
                    peak=v[np.argmax(t)],v05=q[0],v16=q[1],v50=q[2],v84=q[3],v95=q[4],edge=w@(abs(v)>125.))
                rows.append(row)
                if f in (.3,.7):print(choice,kind,'ln',row['log'],row['peak'],q,flush=True)
    p=F/tag;p.mkdir(exist_ok=True)
    save(p/f'{key}_{j}.csv',rows)
if __name__=='__main__':test(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),float(sys.argv[2]))
