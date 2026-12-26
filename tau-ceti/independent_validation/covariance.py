"""Training-only variance components for the residual along-scan bias.

The restricted likelihood removes each star's astrometry and fits a common
three-parameter residual offset trend. The previous detector slopes are
conditioned upon. An additive low-rank group term separates visit-timescale
correlation from a constant shared by all visits of the same star.
"""
from study import *
from scipy.optimize import minimize,brentq
from scipy.stats import chi2
UNIT=100.

class Noise:
    def __init__(self,stars,beta,m,orbit=False):
        self.n=len(stars)
        N=max(s.st.n for s in stars)
        self.y=np.zeros((self.n,N))
        self.c=np.zeros_like(self.y)
        self.lam=np.zeros_like(self.y)
        self.keep=np.zeros_like(self.y,dtype=bool)
        self.H=np.stack([s.H[:3] for s in stars])
        sig=[]
        self.full=[]
        for i,s in enumerate(stars):
            X=np.c_[s.X,s.A] if orbit else s.X
            n=len(s.X)-X.shape[1]
            L=np.linalg.qr(X,mode='complete')[0][:,X.shape[1]:]
            Z=np.eye(s.st.groups)[s.g-1]
            lam,F=np.linalg.eigh(L.T@Z@Z.T@L)
            P=F.T@L.T
            c=P@np.ones(s.st.n)
            y=P@(s.y[:,m]-s.corr(beta))/UNIT
            self.c[i,:n]=c
            self.y[i,:n]=y
            self.lam[i,:n]=np.maximum(0,lam)
            self.keep[i,:n]=True
            self.full.append(P@Z)
            sig.append(np.linalg.norm(y-c*(c@y)/(c@c))/np.sqrt(n-1))
        self.x0=np.r_[.08,.12,np.log(sig)]

    def likelihood(self,x,full=False):
        # Variance of the stellar constant in (100 μas)^2, group correlation, log SDs.
        v,r=x[:2]
        s2=np.exp(2*x[2:,None])
        d=s2*(1.+r*(self.lam-1.))
        inv=self.keep/d
        c=self.c
        a=inv*c
        b=(a*c).sum(1)
        factor=1.+v*b
        ac=b/factor
        at=(a*self.y).sum(1)/factor
        G=(self.H.T*ac)@self.H
        Hinv=np.linalg.inv(G)
        beta=Hinv@self.H.T@at
        z=self.y-c*(self.H@beta)[:,None]
        w=inv*z-(v*(a*z).sum(1)/factor)[:,None]*a
        ldet=(np.log(d)*self.keep).sum()+np.log(factor).sum()+np.linalg.slogdet(G)[1]
        val=ldet+np.sum(w*z)
        # For the restricted precision P, trace(P dV) - y' P dV P y.
        h=((self.H@Hinv)*self.H).sum(1)
        diag=inv-a**2*(v/factor+h/factor**2)[:,None]
        g=diag-w**2
        dv=(ac-h*ac**2-((c*w).sum(1))**2).sum()
        dr=(g*s2*(self.lam-1.)).sum()
        ds=2.*(g*d).sum(1)
        if full:return val,beta,Hinv,ac
        return val,np.r_[dv,dr,ds]

    def direct(self,x):
        # Recompute by dense solves on each projected star, without rank-one identities.
        G=np.zeros((3,3))
        b=np.zeros(3)
        val=0.
        for j,J in enumerate(self.full):
            n=J.shape[0]
            y=self.y[j,:n]
            c=self.c[j,:n]
            A=c[:,None]*self.H[j]
            V=np.exp(2*x[2+j])*((1-x[1])*np.eye(n)+x[1]*J@J.T)+x[0]*np.outer(c,c)
            B=np.linalg.solve(V,np.c_[A,y])
            G+=A.T@B[:,:3]
            b+=A.T@B[:,3]
            val+=np.linalg.slogdet(V)[1]+y@B[:,3]
        return val+np.linalg.slogdet(G)[1]-b@np.linalg.solve(G,b)
    def test(self):
        x=self.x0.copy()
        f,g=self.likelihood(x)
        close(f,self.direct(x),1.e-6)
        for i in [0,1,3,6,len(g)-1]:
            h=np.zeros_like(g)
            h[i]=1.e-5
            close(g[i],(self.likelihood(x+h)[0]-self.likelihood(x-h)[0])/2.e-5,.0001)
    def optimize(self,start=None,fixed=None):
        mask=np.ones(len(self.x0),dtype=bool)
        seed=self.x0.copy() if start is None else start.copy()
        for j,v in (fixed or {}).items():
            mask[j]=False
            seed[j]=v
        def fun(z):
            x=seed.copy()
            x[mask]=z
            val,d=self.likelihood(x)
            return val,d[mask]
        bounds=np.array([(0,2500),(0,.97)]+[(-6.,12.)]*self.n)[mask]
        r=minimize(fun,seed[mask],jac=True,bounds=bounds,method='L-BFGS-B',
                  options=dict(ftol=5.e-14,gtol=1.e-6,maxiter=600,maxls=70))
        if not r.success:raise RuntimeError(r.message)
        seed[mask]=r.x
        return seed,float(r.fun)
    def profile(self,x,f,i):
        # Conditional likelihood-ratio support interval. A boundary is reported as such.
        boundary=chi2.ppf(.95,1)
        def eval_at(a):
            return self.optimize(x,{i:a})[1]-f-boundary
        lo=brentq(eval_at,0.,x[i],xtol=2.e-5) if x[i]>0 and eval_at(0.)>0 else 0.
        end=.97 if i==1 else max(x[i]*2,1.)
        if i==0:
            while end<2500 and eval_at(end)<0:end*=2
        hi=brentq(eval_at,x[i],end,xtol=2.e-5) if eval_at(end)>0 else end
        return np.sqrt([lo,hi])*UNIT if i==0 else (lo,hi)

def estimate():
    p=original()
    rows=[]
    st=[]
    for m,method in enumerate(METHODS):
        beta=coefs(m,'visits')[0]
        for key in ['all','orbits','screened','independent']:
            J=p.train
            if key=='screened':
                J=J[p.s.screened.iloc[J].to_numpy(bool)]
            stars=[p.stars[i] for i in J]
            model=Noise(stars,beta,m,orbit=key=='orbits')
            if key=='all':model.test()
            fixed={1:0.} if key=='independent' else {}
            x,f=model.optimize(fixed=fixed)
            v,h,q,wi=model.likelihood(x,True)
            close(f,v,1.e-6)
            alt,ff=model.optimize(x,{**fixed,0:0.})
            assert f<=ff+1.e-5
            row=dict(method=method,cohort=key,n=len(J),tau=UNIT*np.sqrt(x[0]),rho=x[1],typical_visit=UNIT*np.median(np.exp(x[2:])),
                     typical_const_error=UNIT*np.median(np.sqrt(1./wi-x[0])),deviance=f,delta_zero=ff-f,
                     mean_adjustment=h[0]*UNIT,G_adjustment=h[1]*UNIT,color_adjustment=h[2]*UNIT)
            if key=='all':
                row['tau_lo'],row['tau_hi']=model.profile(x,f,0)
                row['rho_lo'],row['rho_hi']=model.profile(x,f,1)
                close(f,model.direct(x),1.e-5)
            rows.append(row)
            for i,s in enumerate(stars):
                st.append(dict(method=method,cohort=key,source_id=s.sid,visit_sd=UNIT*np.exp(x[i+2]),
                               measurement_se=UNIT*np.sqrt(1./wi[i]-x[0])))
            print(method,key,len(stars),round(row['tau'],2),round(row['rho'],3),round(row['delta_zero'],2),flush=True)
    store_table('variance',rows)
    store_table('noise_stars',st)

if __name__=='__main__':estimate()
