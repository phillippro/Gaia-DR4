"""Train a damped cosine on published HARPS LBL FWHM alone.
Use a flat mean in each fiber era, independent mean-reverting processes.
The velocity analysis includes a sensitivity grid; training never uses RV.
"""
from stellar_data import D,read,save
from scipy.special import logsumexp
import numpy as np
def kernels(t,y,e,P,T,A,J):
    # Vectorized over hyperparameter choices. Stationary variance = A**2.
    q=A**2;U=q;V=np.zeros_like(q);W=q
    x0=x1=y0=y1=N=R=S=ld=0.
    for d,z,err in zip(np.r_[0.,np.diff(t)],y-y.mean(),e):
        a=np.exp(-d/T);b=2*np.pi*d/P;c=a*np.cos(b);s=a*np.sin(b)
        u,v=c*U-s*V,c*V-s*W
        p,r=s*U+c*V,s*V+c*W
        U,V,W=u*c-v*s+q*(1.-a*a),u*s+v*c,p*s+r*c+q*(1.-a*a)
        H=U+J*J+err*err;g=U/H;k=V/H
        U,V,W=U-g*U,V-g*V,W-k*V
        x0,x1,y0,y1=c*x0-s*x1,s*x0+c*x1,c*y0-s*y1,s*y0+c*y1
        b=1.-x0;l=z-y0
        x0+=g*b;x1+=k*b;y0+=g*l;y1+=k*l
        N=N+b*b/H;R=R+b*l/H;S=S+l*l/H;ld=ld+np.log(H)
    return -.5*(ld+np.log(N)+S-R*R/N)
def check(t,y,e,P,T,A,J):
    dt=t[:,None]-t
    C=np.diag(e*e+J*J)+A*A*np.exp(-abs(dt)/T)*np.cos(2.*np.pi*dt/P)
    Y=np.linalg.solve(np.linalg.cholesky(C),np.c_[np.ones(len(t)),y-y.mean()])
    h=Y.T@Y
    return -.5*(np.linalg.slogdet(C)[1]+np.log(h[0,0])+h[1,1]-h[0,1]**2/h[0,0])
def main(n=18):
    from scipy.stats import qmc
    table=read(D/'stellar_bins.csv')
    u=qmc.Sobol(4,scramble=True,seed=221423).random_base2(n)
    x=np.exp(np.log([18.,8.,.3,.1])+u*np.log(np.array([50.,600.,35.,25.])/[18.,8.,.3,.1]))
    Q=[]
    for inst in ('LBLpre','LBLpost'):
        arr=np.array([[float(k[q]) for q in ['t','FWHM','sFWHM']] for k in table if k['inst']==inst])
        ll=np.concatenate([kernels(*arr.T,*p.T) for p in np.array_split(x,2**max(n-14,0))])
        m=ll.argmax()
        assert abs(check(*arr.T,*x[m])-ll[m])<1.e-7
        Q.append(ll)
    out=[];data={}
    for key,q in zip(['pre','post','joint'],Q+[Q[0]+Q[1]]):
        w=np.exp(q-logsumexp(q));r=dict(sample=key,ess=1./(w@w),lnZ=logsumexp(q)-np.log(len(q)))
        for i,name in enumerate(('rotation','tau','amp','white')):
            ix=np.argsort(x[:,i]);y=x[ix,i];c=w[ix].cumsum()-.5*w[ix]
            for tag,a in zip(('q05','q16','q50','q84','q95'),np.interp([.05,.16,.5,.84,.95],c,y)):
                r[name+'_'+tag]=a
            r[name+'_map']=x[q.argmax(),i]
        out.append(r)
    save('spin',out)
    w=np.exp(Q[0]+Q[1]-logsumexp(Q[0]+Q[1]))
    ix=np.searchsorted(np.cumsum(w),(np.arange(4096)+.5)/4096.)
    np.savez_compressed(D/'spin.npz',hypers=x[ix])
    print(out[-1],flush=True)
if __name__=='__main__':main(20)
