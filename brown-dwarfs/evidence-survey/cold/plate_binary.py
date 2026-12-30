"""Absolute astrometry and optical predictions for both J1316 binaries.

Under independent pointing, integrate all Gaussian calibration parameters
conditional on each outer orbit and its pointing scale. First condition
the B centre of mass on the old optical epochs. Propagate the updated
B parallax distribution, including its normalization, into the likelihood
of the two distances. Repeat this elimination for every proposed small
orbit, as the inferred parallax and the optical colour response can move.
"""
import sys,os,zlib
from itertools import product
from collections import defaultdict
from types import SimpleNamespace
from scipy.stats import qmc
import numpy as np
from plate_likelihood import plate,ColorPosition,change
from plate_signal import aggregate,add
from variable_arc import empirical
from paired_signal import params,draw,copy,vector,predict,Pair,Y
from rotation_restrict import design
def peak(x):return np.max(abs(x))
class Marginal:
    def __init__(self,arc,d,x):
        self.a=arc;self.d=d;self.x=x
        n=len(x);m=arc.met;c=arc.c
        self.J=d['j']
        self.K=m.K;self.V=m.V
        M=c.M[:6]
        self.M=M
        self.Q=1./(m.e[None,:]+self.J[:,None]**-2)
        self.U=m.V.T@M.T
        self.D=x@m.K+m.g
        self.b=self.D@m.V
        self.cal=arc.p[:6]+c.mu[:6]-x@M.T+(self.Q*self.b)@self.U
        self.cal[:,:4]+=(d['frac']-arc.L)[:,None]*arc.ref
        C=c.inv[:6,:6]+(self.U.T[None]*self.Q[:,None,:])@self.U
        self.C=.5*(C+C.transpose(0,2,1))
        self.S=np.linalg.cholesky(self.C[:,:5,:5])
        self.plx=self.cal[:,4]
        self.var=self.C[:,4,4]
        self.err=0.
        # Directly reconstruct the unprojected normal equations for
        # independent tests of the mean, covariance and displacement.
        self.direct={}
        nj=m.L.shape[1]
        L=np.zeros((c.u,c.b+nj))
        L[:c.b,:c.b]=np.eye(c.b)
        L[c.b:,c.b:]=m.L
        D=L.T@c.K@L
        for i in {0,n-1,n//2,int(np.argmax(self.J))}:
            H=D.copy();H[c.b:,c.b:]+=np.eye(nj)/self.J[i]**2
            T=np.linalg.inv(H)
            u=np.r_[np.zeros(c.b),x[i]]
            b=-T@L.T@(c.K@u+c.f)
            mean=arc.p[:6]+b[:6]
            mean[:4]+=(d['frac'][i]-arc.L)*arc.ref
            self.err=max(self.err,peak(T[:6,:6]-self.C[i]),peak(mean-self.cal[i]))
            self.direct[i]=(H,T,L,u,b)
        assert self.err<2.e-5,self.err
    def shift(self,v,test):
        r=v@self.K
        t=r@self.V
        g=-np.sum(v*(self.D+.5*r),axis=1)+np.sum(t*self.Q*(self.b+.5*t),axis=1)
        dc=-v@self.M.T+(self.Q*t)@self.U
        if test:
            self.err=max(self.err,peak(change(self.a,self.d,self.x,v)-self.d['cal'][:,:6]-dc))
            c=self.a.c
            for i,(H,T,L,u,b)in self.direct.items():
                h=u+np.r_[np.zeros(c.b),v[i]]
                w=-T@L.T@(c.K@h+c.f)
                fun=lambda a,z: -a@(.5*c.K@a+c.f)+.5*z@H@z
                self.err=max(self.err,peak(w[:6]-b[:6]-dc[i]),abs(fun(h,w)-fun(u,b)-g[i]))
            assert self.err<2.e-5,self.err
        return self.cal+dc,g
def agree(ma,va,mb,vb,sig=.15):
    s=2.*sig*sig
    v=va+vb+s
    assert np.min(v)>0.
    return -.5*(np.log(v/s)+(ma-mb)**2/v)
class Extend:
    def __init__(self,b,m,p,kind='reference'):
        self.obj=b;self.b=m;self.p=p
        w,g={'single':(0.,0.),'loose':(.085,.065)}.get(kind,(.05,.04))
        col=self.col=ColorPosition(b,p,w,g)
        self.X=p.X[:,[0,1,2,3,5]]
        self.F=self.X[None]@m.S
        self.w=(col.G@col.root if col.root is not None else np.zeros((len(self.X),0)))
        self.err=0.
    def run(self,cal,signal=None,test=False):
        p=self.p;m=self.b;c=self.col
        # The covariance of the Gaia calibration depends on the jitter
        # node, but is independent of an added deterministic displacement.
        y=p.obs[None]-cal[:,:5]@self.X.T
        y-=(c.f-c.mass)[:,None]*c.r.reshape(len(y),-1)
        R=c.r
        if signal is not None:
            d=predict(signal,p.t)
            R=R-d if self.obj['which']==1 else R+d
            y-=self.obj['beta']*d.reshape(len(y),-1)
        R=R.reshape(len(y),-1)
        if hasattr(self,'response'):y-=self.response*R
        out=np.empty((len(y),3))
        for i in range(0,len(y),256):
            sl=slice(i,i+256)
            x=np.concatenate([self.F[sl],R[sl,:,None]*self.w[None]],axis=2)
            G=x.transpose(0,2,1)@p.K
            V=np.eye(x.shape[2])+G@x
            # V^{-1} acts on the joint calibration and colour offsets
            # after prewhitening their priors. Retrieve both moments of
            # the updated parallax, not just the change to chi squared.
            h=G@y[sl,:,None]
            k=np.zeros_like(h)
            k[:,:5,0]=m.S[sl,4,:]
            b=np.linalg.solve(V,np.concatenate([h,k],axis=2))
            u=(h[:,:,0]*b[:,:,0]).sum(1)
            s,z=np.linalg.slogdet(V)
            assert np.min(s)>0.
            out[sl,0]=c.ln-.5*(np.sum(y[sl]*(y[sl]@p.K),axis=1)+z-u)
            out[sl,1]=cal[sl,4]+np.sum(k[:,:,0]*b[:,:,0],axis=1)
            out[sl,2]=np.sum(k[:,:,0]*b[:,:,1],axis=1)
            if test and i==0:
                for j in {0,len(G)-1,int(np.argmax(z))}:
                    D=p.C+x[j]@x[j].T
                    v=self.X@m.C[j,:5,4]
                    f=np.linalg.solve(D,np.c_[y[j],v])
                    L=-.5*(2*p.n*np.log(2.*np.pi)+np.linalg.slogdet(D)[1]+y[j]@f[:,0])
                    u0=np.array([L,cal[j,4]+v@f[:,0],m.var[j]-v@f[:,1]])
                    self.err=max(self.err,peak(u0-out[j]))
                assert self.err<2.e-6,self.err
        assert np.min(out[:,2])>0. and np.max(out[:,2]-m.var)<1.e-8
        return out.T
def run(tag,rep,component,primary,matched,law,level,rpt,modes):
    n=1<<level
    seed=zlib.crc32(f'newps_{tag}_{component}_{primary}_{matched}_{law}_{rep}'.encode())
    paramsA=empirical('a1','leave',1.)[0]
    pair=Pair(rep,n,primary=paramsA,src='vrState')
    A=Marginal(pair.a,pair.da,pair.x)
    B=Marginal(pair.b,pair.db,pair.y)
    # Fix the mass scale of each physical trial to the conditional
    # common distance under its parent outer orbit. This avoids using
    # a random calibration draw to set the mass of the inner object.
    va=A.var+.15**2;vb=B.var+.15**2
    p=(vb*A.plx+va*B.plx)/(va+vb)
    a=params(pair.a,pair.da,pair.da['mass']*(pair.a.plx/p)**3,primary)
    b=params(pair.b,pair.db,pair.db['mass']*(pair.b.plx/p)**3,component)
    mult=-b['beta']/a['beta']
    scale=(a['host']/b['host'])**(2./3.)*abs(mult)
    cap=np.minimum.reduce([np.full(n,13.),13./scale,.5*b['host'],.5*a['host']/scale])
    hi=np.clip(np.log(cap)/np.log(13.),0.,1.)
    models={k:Extend(b,B,plate('w33',k if k not in ('single','loose')else 'reference'),k)for k in modes}
    before=dict(Gaia=(np.zeros(n),B.plx,B.var))
    before.update({k:v.run(B.cal,test=True)for k,v in models.items()})
    variables=defaultdict(list);table={k:defaultdict(list) for k in before}
    equality=0.
    dim=9 if matched else 14
    U=qmc.Sobol(dim,seed=seed).random_base2(level+rpt).reshape(-1,n,dim)
    rng=np.random.default_rng(seed+17)
    for j,z in enumerate(U):
        rng.shuffle(z)
        if matched:
            assert law=='high'
            u,dens=design(z,hi)
            sb=draw(b,u,p,law)
            sa=copy(b,a,u,p,sb,mult)
            equality=max(equality,peak(sb['par'][:,3:]*b['beta']+sa['par'][:,3:]*a['beta']),peak(sb['mp']*scale-sa['mp']))
            ok=(dens>0.)&(sa['mp']>=1.)&(sa['mp']<=13.)
            assert equality<1.e-7
        else:
            dens=np.ones(n)
            sb=draw(b,z,p,law)
            sa=draw(a,z[:,7:],p,law)
            ok=(sa['mp']<=13.)&(sb['mp']<=13.)
        guard=np.minimum(sa['guard'],sb['guard'])
        add(variables,dict(m=sb['mp'],period=sb['par'][:,0]*Y,planet=sa['mp'],pA=sa['par'][:,0]*Y,
                           guard=guard,pass5=ok&(guard>=5.),adjust=np.log(np.maximum(1.e-100,dens))))
        x=vector(a,sa);y=vector(b,sb)
        ca,ga=A.shift(x,j==0);cb,gb=B.shift(y,j==0)
        sim=dict(Gaia=(np.zeros(n),cb[:,4],B.var))
        sim.update({k:v.run(cb,signal=sb['par'],test=(j==0))for k,v in models.items()})
        for k,t in table.items():
            l0,b0,v0=before[k];l1,b1,v1=sim[k]
            val=dict(null=l0+agree(A.plx,A.var,b0,v0),
                     A=l0+ga+agree(ca[:,4],A.var,b0,v0),
                     B=l1+gb+agree(A.plx,A.var,b1,v1))
            if not matched:val['both']=l1+ga+gb+agree(ca[:,4],A.var,b1,v1)
            add(t,val)
        if j==0:
            print('calibration',max(A.err,B.err),'optical',max(m.err for m in models.values()),'plx',np.median(p),flush=True)
    lab=dict(tag=tag,key='w33',kind='images',vis='all',law=law,matched=matched,component=component,primary=primary,
        rep=rep,seed=seed,N=n,repeat=1<<rpt,guided=int(matched),nrv=0,error=max(m.err for m in models.values()),
        mirror=equality,check=max(A.err,B.err,pair.err),axis=0.)
    q=aggregate(tag,lab,variables,table)
    for d in q:
        if d['guard']==5.:print(tag,component,primary,matched,d['method'],d['A']-d['null'],d['B']-d['null'],d['A_ess'])
if __name__=='__main__':
    tag,targets,stars,matched,laws,power,repeat,modes=sys.argv[1:9]
    cs=list(product(*[list(map(int,z.split(',')))for z in (targets,stars,matched)],laws.split(',')))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cs))
    run(tag,rep,*cs[j],int(power),int(repeat),modes.split(','))
