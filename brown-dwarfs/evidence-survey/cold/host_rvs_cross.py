"""Predict the Ca triplet using only velocity shifts from weaker lines.

A mask's constant and long-term trend are fitted on its own pixels. The
two sine coefficients can be held fixed to those of the other mask, or
fitted jointly. The selected periods are diagnostics. No probability of
an independent detection is assigned to these comparisons.
"""
from host_rvs_search import *
from scipy.optimize import minimize
from types import SimpleNamespace
class Curve:
    def __init__(self,R,key,vis,sel,X):
        self.X=X;self.ref=key[0];self.mask=key[1]
        with np.load(CACHE/f'w23_{data_id(*key,vis)}.npz')as d:
            assert list(d['id'])==[int(r['tid'])for r in R]
            self.v=v=d['v'];L=d['L'][:,sel,:]
            self.width=d['h']
        self.best=v[np.argmax(logsumexp(L.sum(1),axis=0))]
        # A vectorized cubic polynomial evaluator at a different
        # apparent stellar velocity on every scan.
        self.C=CubicSpline(v,L,axis=2).c
        self.n=L.shape[1];self.rows=np.arange(self.n);self.dv=v[1]-v[0]
        assert np.ptp(np.diff(v))<1.e-9
        t=np.linspace(-18.,19.,self.n)
        q,u=self.local(t)
        expected=logsumexp(np.array([np.diag(CubicSpline(v,z,axis=1)(t)).sum()for z in L]))
        self.check=abs(q-expected)
        assert self.check<2.e-6
    def local(self,t):
        i=np.clip(np.floor((t-self.v[0])/self.dv).astype(int),0,len(self.v)-2)
        a,b,c,d=self.C[:,i,:,self.rows].transpose(1,0,2)
        x=(t-self.v[i])[:,None]
        L=(((a*x+b)*x+c)*x+d).sum(0)
        u=logsumexp(L)
        return u,((3.*a*x+2.*b)*x+c)@np.exp(L-u)
    def fit(self,Z=None,force=None,expand=None):
        H=self.X;shift=np.zeros(self.n);x=np.r_[self.best,np.zeros(H.shape[1]-1)]
        if expand is not None:H=np.c_[H,expand];x=np.r_[x,np.zeros(expand.shape[1])]
        if Z is not None:
            if force is None:H=np.c_[H,Z];x=np.r_[x,0.,0.]
            else:shift=Z@force
        def fun(p):
            v=H@p+shift
            if max(abs(v))>60.:
                a=v-np.clip(v,-60.,60.)
                return 1.e6+sum(a*a),2.*(a@H)
            l,y=self.local(v)
            return -l,-H.T@y
        r=minimize(fun,x,jac=True,method='BFGS',options={'gtol':5.e-7})
        dif=np.eye(len(r.x))*1.e-4
        G=np.stack([(fun(r.x+j)[1]-fun(r.x-j)[1])/2.e-4 for j in dif])
        assert max(abs(r.jac))<1.e-3
        assert min(np.linalg.eigvalsh(G))>0.
        return SimpleNamespace(x=r.x,log=-r.fun,grad=max(abs(r.jac)),cov=np.linalg.inv(G),H=H)
def joint(a,b,Z,fa,fb):
    na=a.X.shape[1];nb=b.X.shape[1]
    x=np.r_[fa.x[:na],fb.x[:nb],.5*(fa.x[-2:]+fb.x[-2:])]
    def fun(q):
        v=Z@q[-2:]
        y,r=a.local(a.X@q[:na]+v);z,s=b.local(b.X@q[na:-2]+v)
        return -y-z,-np.r_[a.X.T@r,b.X.T@s,Z.T@(r+s)]
    q=minimize(fun,x,jac=True,method='BFGS',options={'gtol':1.e-6})
    assert max(abs(q.jac))<1.e-3
    return -q.fun,q.x[-2:],max(abs(q.jac))
def amplitude_phase(d,key,x):
    d[key+'_cos']=x[-2];d[key+'_sin']=x[-1]
    d[key+'_K']=np.linalg.norm(x[-2:]);d[key+'_phi']=np.arctan2(x[-1],x[-2])/(2.*np.pi)
def check(ref,vis,mode):
    R=[r for r in rd(F/'w23_epochs.csv')if vis=='all'or r['keep']=='1']
    t=np.array([float(r['tRC'])for r in R])-7.5*Y
    keep,X=nuisance(R,t,mode)
    a,b=[Curve(R,(ref,mask,'main'),vis,keep,X)for mask in ('metal','core')]
    t=t[keep]
    a0=a.fit();b0=b.fit()
    tab=[]
    for period in [1.2607845077307545,1.7798614280380036,1.0504,2.022,2.657368972429797]:
        ang=T*t/period;Z=np.column_stack([np.cos(ang),np.sin(ang)])
        fa=a.fit(Z);fb=b.fit(Z)
        forceA=a.fit(Z,fb.x[-2:]);forceB=b.fit(Z,fa.x[-2:])
        ll,pair,g=joint(a,b,Z,fa,fb)
        delta=fa.x[-2:]-fb.x[-2:]
        H=fa.cov[-2:,-2:]+fb.cov[-2:,-2:]
        w=dict(ref=ref,vis=vis,mode=mode,period=period,n=len(t),cols=len(X.T),check=max(a.check,b.check),
            derivative=max(g,max(f.grad for f in (a0,b0,fa,fb,forceA,forceB))),
            metal=2.*(fa.log-a0.log),calcium=2.*(fb.log-b0.log),joint=2.*(ll-a0.log-b0.log),
            delta=2.*(fa.log+fb.log-ll),agreement=delta@np.linalg.solve(H,delta),
            ca_given_metal=2.*(forceB.log-b0.log),metal_given_ca=2.*(forceA.log-a0.log))
        for key,x in [('metal',fa.x),('ca',fb.x),('both',pair)]:amplitude_phase(w,key,x)
        for k,fp in [('metal',fa),('ca',fb)]:
            v=fp.cov[-2:,-2:]
            w.update({k+'_xx':v[0,0],k+'_xy':v[0,1],k+'_yy':v[1,1]})
        if len(tab)==0:print(ref,vis,mode,*[round(w[k],4)for k in ('metal','calcium','joint','delta','ca_given_metal','metal_K','ca_K')],flush=True)
        tab.append(w)
    return tab
if __name__=='__main__':
    tag=sys.argv[1]
    ref,vis=list(itertools.product(('gl752','w21'),('all','clean')))[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    d=F/tag;d.mkdir(exist_ok=True)
    rows=sum([check(ref,vis,mode)for mode in ('flat','drift','curve','angle','quality','field')],[])
    save(d/f'cross_{ref}_{vis}.csv',rows)
