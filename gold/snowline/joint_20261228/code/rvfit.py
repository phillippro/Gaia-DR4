"""Local, simultaneous multiple-Keplerian fits in the primary RV data. No planet-count search here."""
from observations import *
from scipy.optimize import least_squares

def model(t,z):
    """Parameters are ln period, ln K, e, omega of the primary, mean longitude at t0."""
    lp,lk,e,w,l=z.reshape(-1,5).T
    n=C*np.exp(-lp)
    K=np.exp(lk)
    nt=t[:,None]*n
    ca,sa=cos_sin(nt+l-w,e)
    b=np.sqrt(1.-e**2)
    d=1.-e*ca
    cf=(ca-e)/d
    sf=b*sa/d
    cw=np.cos(w);sw=np.sin(w)
    y=K*((cf+e)*cw-sf*sw)
    dn=b/d**2
    de=sf*(2.+e*cf)/(1.-e**2)
    df=-K*(sf*cw+cf*sw)
    dl=df*dn
    J=np.stack((-nt*dl,y,K*cw+df*de,df-K*e*sw-dl,dl),axis=-1)
    return y,J.reshape(len(t),-1)

def geometry(init,t0,T):
    p=arr(init,'seed_p');K=arr(init,'seed_K')
    e=arr(init,'seed_e');w=arr(init,'seed_w');l=(w+arr(init,'seed_M')+C*t0/p)%C
    z=np.c_[np.log(p),np.log(K),e,w,l]
    width=np.minimum(.30,.55*p/T)
    lo=np.column_stack((np.log(p)-width,np.log(K)-2.8,np.zeros(len(p)),w-3*C,l-3*C))
    hi=np.column_stack((np.log(p)+width,np.log(K)+2.,np.full(len(p),.98),w+3*C,l+3*C))
    # Local-mode regularization is deliberately weak near a well-measured RV solution.
    scale=np.column_stack((1.25*width,np.full(len(p),1.),np.full(len(p),.46),np.full(len(p),1.e3),np.full(len(p),1.e3)))
    return [a.ravel() for a in (z,lo,hi,scale)]

def orient(t,z,y,Q,s,small_e):
    """Variable projection at fixed eccentric anomaly, to resolve the literature node convention."""
    a=z.copy().reshape(-1,5)
    p=np.exp(a[:,0])
    if small_e:a[:,2]=np.minimum(a[:,2],.10)
    e=a[:,2]
    m=a[:,4]-a[:,3]
    ca,sa=cos_sin(C*t[:,None]/p+m,e)
    B=np.stack([(ca-e)/(1-e*ca)+e,-np.sqrt(1-e**2)*sa/(1-e*ca)],axis=-1).reshape(len(t),-1)
    x=project(Q,B/s[:,None]);u=project(Q,y/s)
    v=np.linalg.lstsq(np.vstack((x,np.diag(.7/np.exp(a[:,1]).repeat(2)))),np.r_[u,np.zeros(B.shape[1])],rcond=1e-10)[0]
    amp=np.hypot(v[::2],v[1::2])
    a[:,1]+=np.log(np.clip(amp/np.exp(a[:,1]),.2,4.))
    w=np.arctan2(v[1::2],v[::2])
    a[:,3]+=((w-a[:,3]+np.pi)%C-np.pi)
    a[:,4]=m+a[:,3]
    return a.ravel()

class Fit:
    def __init__(self,v,init,jit,drift=True,activity=True):
        self.v=v
        self.init=init
        self.t0=np.mean(v['day'])
        self.t=t=v['day']-self.t0
        self.T=T=np.ptp(t)
        self.y=y=v['y']
        self.noise=jit
        self.err=v['err']
        off,act=rvdesign(t,v['ch'],v['activity'])
        X=off
        if drift and T>YEAR and len(t)>len(init)*5+X.shape[1]+3:X=np.c_[X,t/YEAR]
        if activity and np.count_nonzero(act)>10 and len(t)>len(init)*5+X.shape[1]+8:X=np.c_[X,act]
        self.X=X
        self.z,self.lo,self.hi,self.prior=geometry(init,self.t0,T)
        self.pmat=np.diag(1./self.prior)
        self.weights(np.hypot(self.err,self.noise))
    def weights(self,s):
        self.s=s
        self.Q=basis(self.X/s[:,None])
        self.cache=None
    def eval(self,z):
        if self.cache is None or not np.array_equal(self.cache,z):
            pred,J=model(self.t,z)
            self.resid=project(self.Q,(pred.sum(1)-self.y)/self.s)
            self.fun=np.r_[self.resid,(z-self.z)/self.prior]
            self.jac=np.vstack((project(self.Q,J/self.s[:,None]),self.pmat))
            self.cache=z.copy()
        return self.fun
    def jacobian(self,z):
        self.eval(z)
        return self.jac
    def minimize(self,start,loss,maxn):
        return least_squares(self.eval,np.clip(start,self.lo+1e-10,self.hi-1e-10),jac=self.jacobian,
            x_scale='jac',bounds=(self.lo,self.hi),loss=loss,f_scale=3.,ftol=3e-7,xtol=1e-8,gtol=1e-7,
            max_nfev=maxn)
    def rawres(self,x):
        vals=model(self.t,x)[0]
        coef=np.linalg.lstsq(self.X/self.s[:,None],(self.y-vals.sum(1))/self.s,rcond=None)[0]
        return self.y-vals.sum(1)-self.X@coef,coef
    def solve(self):
        z=self.z
        starts=[orient(self.t,z,self.y,self.Q,self.s,k) for k in (False,True)]
        # Try the reported phase as well when it predicts the primary's velocities.
        if np.sum(abs(self.eval(z)))<1.8*np.sum(abs(self.eval(starts[0]))):starts.append(z)
        fits=[self.minimize(s,'soft_l1',75) for s in starts]
        sol=min(fits,key=lambda r:r.cost)
        self.altcost=np.sort([r.cost for r in fits])[1]-sol.cost
        x=sol.x
        for j in range(3):
            res,coef=self.rawres(x)
            dof=max(5,len(res)-self.Q.shape[1]-len(z))
            factor=np.sqrt(min(2,len(res)/dof))
            width=mad(res)*factor
            self.jitter=max(1.4,np.sqrt(max(0.,width**2-np.median(self.err**2))))
            # Report severe residuals. They cannot silently turn a provisional signal into a precise mass.
            er=np.hypot(self.err,self.jitter)
            w=np.maximum(1,abs(res/er)/4.)
            self.nout=sum(w>1)
            self.weights(er*w)
            sol=self.minimize(x,'linear',90)
            x=sol.x
        self.solution=sol
        self.x=x
        self.res,self.coef=self.rawres(x)
        self.cov=np.linalg.pinv(sol.jac.T@sol.jac,rcond=1e-13)
        dof=max(1,len(self.y)-len(self.coef)-len(z))
        self.red=np.sum((self.res/self.s)**2)/dof
        self.cov*=max(1,self.red)
        self.bound=(np.minimum(x-self.lo,self.hi-x)/self.prior).reshape(-1,5)[:,:2].min(1)<.015
        return self
    def report(self,info):
        m=float(info['msun'])
        n=len(self.init)
        vv,J=model(self.t,self.x)
        out=[]
        for j,u in enumerate(self.init):
            lp,lk,e,w,l=self.x[5*j:5*j+5]
            p=np.exp(lp);k=np.exp(lk)
            planet=u['planet']
            sigma=np.sqrt(np.maximum(0,np.diag(self.cov)[j*5:j*5+5]))
            # Improvement when this signal is removed, reprojecting the linear terms.
            removed=project(self.Q,(self.res+vv[:,j])/self.s)
            gain=(removed@removed-(self.res/self.s)@(self.res/self.s))
            M=(l-w-C*self.t0/p)%C
            q=fromK(p,m,k,e)
            dp=abs(lp-np.log(float(u['seed_p'])))
            dk=abs(np.log(q/float(u['seed_msini'])))
            quality=[]
            def check(test,flag):
                if test:quality.append(flag)
            check(gain<25,'weak')
            check(self.T/p<.80,'arc')
            check(sigma[0]>.12 or sigma[1]>.35 or self.bound[j],'unstable')
            check(dp>.15 or dk>.48,'mismatch')
            check(self.jitter>max(12.,k*.5) or self.red>3. or self.nout>.1*len(self.t),'residual')
            check(len(self.t)-self.Q.shape[1]-len(self.x)<8,'few')
            check(not self.solution.success,'convergence')
            check(e>=.972,'high_e')
            out.append(dict(star=info['star'],host=info['host'],planet=planet,role=u['role'],primary=info['primary'],
              n=len(self.t),channels=info['ninst'],ncomp=n,slot=j,t0=self.t0,span=self.T/p,seed_p=u['seed_p'],
              seed_msini=u['seed_msini'],p=p,dp=p*sigma[0],K=k,dK=k*sigma[1],e=e,de=sigma[2],w=w%C,
              phase=M,msini=q,a=axis(p,m,q),delta_chi2_cond=gain,jitter=self.jitter,reduced=self.red,
              outliers=self.nout,period_shift=dp,amp_shift=dk,second_cost=self.altcost,
              flag='|'.join(quality) or 'ok',usable=int(not quality)))
        return out

def run(only=None):
    store=Store()
    anchors=groups(read(D/'anchors.csv'),'star')
    results=[]
    fits={}
    for step,(star,a) in enumerate(anchors.items()):
        i=int(star);meta=store.cal[i]
        if only and meta['host'] not in only:continue
        v=store.rvdata(i)
        fit=Fit(v,a,float(meta['jitter'])).solve()
        summary=fit.report(meta)
        results.extend(summary)
        for k in ('x','cov','s','coef','res','lo','hi'):fits[f'{star}_{k}']=getattr(fit,k)
        if only or step%10==0:
            print(step,meta['host'],len(v['day']),[(round(x['p'],2),round(x['msini'],2),x['flag']) for x in summary],flush=True)
    if not only:
        save(R/'rv_modes.csv',results)
        np.savez_compressed(R/'rv_modes.npz',**fits)
        from collections import Counter
        print(Counter(r['flag'] for r in results if r['role']=='plot'))
if __name__=='__main__':
    import sys
    run(sys.argv[1:])
