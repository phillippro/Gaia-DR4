"""Integrate a possible stellar planet on both 0 and B posterior draws.

A velocity periodogram at a *fixed* null state supplies only proposal
coordinates. The target uses all astrometry and velocities, every noise
parameter sampled by the original fit and the unmodified Hill prior.
Proposal samples in velocity coefficient space are converted to log mass
and argument of periastron with the exact two-dimensional Jacobian.
"""
from velocity_alias import *
from scipy.stats import qmc
from scipy.special import ndtri
import hashlib,time
TWOPI=2.*np.pi
MLO=.03;MHI=13.;LOGM=np.log(MHI/MLO)
def speed(ma,p,ci):
    return TWOPI*AU/86400./p*np.cbrt(ma*(p/YR)**2)/(ma*MJ)*np.sqrt(1.-ci**2)
def design_rv(dt,p,e,ell):
    f=TWOPI*(dt/p[:,None])+ell[:,None]
    z=e[:,None];a=f+.85*z*np.sign(np.sin(f))
    for j in range(10):
        b=(a-z*np.sin(a)-f)/(1.-z*np.cos(a));a-=b
        if abs(b).max()<2.e-11:break
    assert abs(b).max()<2.e-10
    c=np.cos(a);h=1./(1.-z*c)
    return np.stack([np.sin(a)*h,-np.sqrt(1.-z*z)*c*h],axis=2)
def choose(x,w):
    return np.asarray([quant(a,w,[.5])[0] for a in x.T])
class RVProposal:
    def __init__(self,m,f,tau,temp):
        X,M,W,t=f
        n=m.nw;d=m.d
        # Reference conditional scan. The closest draw to the median
        # normed state has physical support even if the median does not.
        mu=choose(X,W)
        scale=np.sqrt(W@((X-mu)**2))
        k=np.argmin(np.sum(((X-mu)/np.maximum(scale,1.e-10))**2,1)-.01*np.log(np.maximum(W,1.e-300)))
        x=X[k,:n];s=mu[n:]
        self.ma=M[k,4]
        self.t=d['tr'];self.dt=self.t-m.ref;self.tau=tau
        self.Y=d['yr']-m.predict(x,'')[0][m.rcol]
        self.parts=[]
        for i,name in enumerate(d['ins']):
            sel=np.flatnonzero(d['ii']==i)
            r=proj(self.t[sel],d['er'][sel],s[6+i],s[3])
            self.Y[sel]-=self.Y[sel].mean()
            self.parts.append((sel,r))
        self.pr=np.zeros(len(self.t))
        for sel,r in self.parts:self.pr[sel]=r@self.Y[sel]
        nb=int(np.ceil(.099*np.ptp(self.t)*12))
        self.edges=np.log(np.linspace(.001,.1,nb+1));self.mass=np.diff(self.edges)/np.log(100.)
        assert abs(self.mass.sum()-1.)<1.e-12
        gain=[]
        for start in range(0,nb,512):
            p=np.exp(-.5*(self.edges[1:]+self.edges[:-1]))[start:start+512]
            z=TWOPI*self.dt/p[:,None]
            A=self.coeffs(np.stack([np.sin(z),-np.cos(z)],axis=2))
            ll,u,v=power(A,tau);gain.extend(ll)
        self.g=np.array(gain)
        # Spread each bin over a few sub-resolution neighbours. Never
        # drop a period because of a low circular likelihood.
        w=probability(temp*self.g+np.log(self.mass))
        sm=np.convolve(w,np.array([1,2,4,5,4,2,1])/19.,mode='same')
        self.w=.30*self.mass+.70*sm/sm.sum()
        self.cdf=np.r_[0.,np.cumsum(self.w)];self.cdf[-1]=1.
        self.k=k
    def coeffs(self,X):
        Z=np.empty_like(X)
        for ix,r in self.parts:
            w=X[:,ix].transpose(1,0,2)
            Z[:,ix]=(r@w.reshape(len(ix),-1)).reshape(w.shape).transpose(1,0,2)
        b=np.einsum('kti,t->ik',X,self.pr)
        M=np.einsum('kti,ktj->ijk',X,Z)
        return M[0,0],M[1,0],M[1,1],b[0],b[1]
    def draw(self,u):
        ix=np.searchsorted(self.cdf,u[:,0],side='right')-1
        f=(u[:,0]-self.cdf[ix])/self.w[ix]
        lp=-self.edges[ix]-f*np.log(100.)*self.mass[ix];p=np.exp(lp)
        rate=np.log(self.mass[ix]/self.w[ix])
        e=.8*u[:,1];ci=2.*u[:,2]-1.;Omega=TWOPI*u[:,3];ell=TWOPI*u[:,4]
        V=design_rv(self.dt,p,e,ell)
        G=self.coeffs(V);_,a,b=power(G,self.tau)
        j0=G[0]+1./self.tau**2;j1=G[1];j2=G[2]+1./self.tau**2
        # Precision Cholesky K=L L^T. Sample z=mean+L^-T u.
        L00=np.sqrt(j0);L10=j1/L00;L11=np.sqrt(j2-L10**2)
        v=ndtri(np.clip(u[:,6:8],1.e-15,1-1.e-15))
        d=v[:,1]/L11;c=(v[:,0]-L10*d)/L00
        x=a+c;y=b+d
        fac=speed(self.ma,p,ci)
        # A defensive mixture on the whole original prior. Draws outside
        # its annulus have identically zero target and still count in N.
        frac=.30;prior=u[:,5]<frac;rad=fac*MLO*np.exp(LOGM*u[:,6])
        x[prior]=(rad*np.sin(TWOPI*u[:,7]))[prior];y[prior]=(rad*np.cos(TWOPI*u[:,7]))[prior]
        d2=(L00*(x-a)+L10*(y-b))**2+(L11*(y-b))**2
        rad=np.hypot(x,y);mass=rad/fac
        ok=(mass>=MLO)&(mass<=MHI)
        # In velocity area, prior = 1/(2*pi*log(Mhi/Mlo)*rad^2).
        q_over_p=L00*L11*np.exp(-.5*d2)*LOGM*rad**2
        ratio=rate-np.log(frac+(1.-frac)*q_over_p)
        ratio[~ok]=-np.inf
        x=np.c_[lp,np.log(np.maximum(mass,1.e-100)),e,ci,Omega,np.mod(np.arctan2(x,y),TWOPI),ell]
        return x,ratio,ok
def check(m,x,X,j):
    h=HOSTS[j];n=m.nw;q=n+len(h)*7
    y0=m.predict(X[:q],h)[0];y1,a,_=m.predict(np.r_[X[:n],x,X[n:q]],'A'+h)
    lp,lm,e,ci,O,w,l=x
    p=np.exp(lp);amp=np.exp(lm)*speed(a[4],p,ci)
    Z=design_rv(m.d['tr']-m.ref,np.array([p]),np.array([e]),np.array([l]))[0]
    delta=Z@np.array([np.sin(w),np.cos(w)])*amp
    err=max(abs((y1-y0)[m.rcol]-delta))
    assert err<1.e-6,err
    return err
def run(key,which,rep,label,power2=18,tau=4.,temp=.76,src=None):
    src=rep%3 if src is None else int(src)
    m,g=loadmodel(key,which,src)
    fit=[reference(m,g,src,j) for j in (0,2)]
    seed=int.from_bytes(hashlib.sha256((str((key,which,rep,label))+'_phys_orbit').encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    N=2**power2;step=512
    sets=[resamp(f[2],N,rng) for f in fit]
    prop=RVProposal(m,fit[0],tau,temp)
    sampler=qmc.Sobol(8,scramble=True,seed=rng)
    n=m.nw;tic=time.time();errs=[];arr=[]
    print(key,src,seed,N,prop.g.max(),prop.ma,flush=True)
    for i in range(0,N,step):
        U=sampler.random(step)
        a,w,keep=prop.draw(U)
        out=np.full((step,2),-np.inf)
        for b,j in enumerate([0,2]):
            X,M,_,_=fit[b]
            ix=sets[b][i:i+step][keep]
            q=X[ix];H=np.c_[q[:,:n],a[keep],q[:,n:]]
            v,B=m.batch(H,'A'+HOSTS[j])
            L=M[ix,21]
            if i==0:
                old=m.batch(q,HOSTS[j])[0]
                np.testing.assert_allclose(old,L,rtol=1.e-10,atol=1.e-6)
                hi=np.flatnonzero(v>-1.e90)
                for k in hi[:10]:errs.append(check(m,a[keep][k],q[k],j))
                valid=np.isin(np.arange(len(ix)),hi)
                np.testing.assert_allclose((v-L)[valid],
                   (B[:,20]-M[ix,20]-.5*(B[:,14:20]-M[ix,14:20]).sum(1))[valid],rtol=1.e-8,atol=1.e-6)
            out[keep,b]=v-L+w[keep]
        arr.append(np.c_[a[:,:4],w,out])
    t=np.vstack(arr);lp,lm,e,ci,w,t0,tb=t.T
    p=np.exp(lp);mass=np.exp(lm)
    base=dict(key=key,case=which,hd=m.k,rep=rep,src=src,seed=seed,label=label,N=N,tau=tau,temp=temp,
        p_peak=np.exp(-prop.edges[prop.g.argmax()]),rv_peak=prop.g.max(),
        valid=np.isfinite(w).mean(),rv_error=max(errs),prior_norm=np.exp(logsumexp(w)-np.log(N)),
        prior_ess=ess(probability(w)),elapsed=time.time()-tic)
    print(base,flush=True)
    rows=[];bins=[];samp=[];peaks=[]
    for b,k in enumerate(['A0','AB_B']):
        R=[t0,tb][b];wgt=probability(R)
        value=logsumexp(R)-np.log(N)
        ix=sets[b]
        parents=np.bincount(ix,weights=wgt)
        grp=logsumexp(R.reshape(16,-1),axis=1)-np.log(N//16)
        row=dict(base,link=k,ln=value,ratio=np.exp(value),ess=ess(wgt),peak=max(wgt),parent_ess=ess(parents),
            parent_peak=max(parents),block_lo=min(grp),block_hi=max(grp),block_sd=grp.std(ddof=1)/4,
            halves=abs(logsumexp(R[:N//2])-logsumexp(R[N//2:])))
        scale=speed(fit[b][1][ix,4],p,ci)*mass/np.sqrt(1.-e*e)
        alpha=1.e3*fit[b][1][ix,7]*mass/fit[b][1][ix,4]/MJ*np.cbrt(fit[b][1][ix,4]*(p/YR)**2)
        for col,x in [('P',p),('e',e),('mass',mass),('K',scale),('alpha',alpha)]:
            for s,v in zip(['05','50','95'],quant(x,wgt,[.05,.5,.95])):row[col+s]=v
        for y in range(16):samp.append(dict(seed=seed,link=k,idx=y,ln=grp[y],frac=np.exp(grp[y]-value)/16))
        for region,edges in [('P',[10.,15.,17.,18.,18.5,19.,19.5,21.,30.,50.,75.,100.,150.,180.,250.,400.,550.,800.,1000.]),
                             ('e',[0.,.2,.4,.6,.7,.76,.8])]:
            var=p if region=='P' else e
            for lo,hi in zip(edges,edges[1:]):
                sel=(var>=lo)&(var<hi)
                frac=wgt[sel].sum()
                if frac==0:continue
                bins.append(dict(seed=seed,link=k,region=region,lo=lo,hi=hi,frac=frac,
                      ess=ess(wgt[sel]),peak=max(wgt[sel])/frac))
        for rank,i in enumerate(np.argsort(wgt)[-24:][::-1]):
            peaks.append(dict(seed=seed,link=k,rank=rank,w=wgt[i],p=p[i],e=e[i],m=mass[i],K=scale[i],alpha=alpha[i],parent=ix[i]))
        rows.append(row)
        print(k,value,ess(wgt),max(wgt),row['halves'],flush=True)
    tag=key+'_'+which+'_'+label+'_'+str(rep)
    for name,body in [('vibins',bins),('vipeak',peaks),('viblock',samp),('visum',rows)]:write(name+'_'+tag,body)
if __name__=='__main__':
    _,token,label,depth,tau,temp,*args=sys.argv
    key,which=token.split('.')
    run(key,which,int(os.environ['SLURM_ARRAY_TASK_ID']),label,int(depth),float(tau),float(temp),*args)

