"""A dense-covariance check independent of the augmented normal equations."""
from extended import *
from check import design,displacement
from scipy.linalg import solve_triangular
import sys
def reference(h,p):
    k=h.K;m=h.extra;A,y,S=design(h,p)
    hip=np.arange(h.nGaia,h.ng)
    S[hip,hip]-=p[4]**2
    Z=np.row_stack([h.cols,np.zeros((len(y)-len(h.cols),m))])
    C=S+Z@Z.T
    L=np.linalg.cholesky(C)
    G=solve_triangular(L,np.column_stack((A,y)),lower=True)
    Q,R=np.linalg.qr(G[:,:-1]);d=G[:,-1]
    sign=np.sign(np.diag(R));R*=sign[:,None];Q*=sign
    x=solve_triangular(R,Q.T@d)
    chi=np.sum((G[:,:-1]@x-d)**2)
    g=-.5*(chi+(len(y)-k)*math.log(T))-np.log(np.diag(L)).sum()-np.log(np.diag(R)).sum()
    b=x+solve_triangular(R,p[30:30+k]);res=y-A@b
    # Conditional Gaussian effect given b.
    E=np.linalg.cholesky(S);Y=solve_triangular(E,Z,lower=True)
    U=np.linalg.cholesky(np.eye(m)+Y.T@Y).T
    c=solve_triangular(U,np.linalg.solve(U.T,Y.T@solve_triangular(E,res,lower=True))+p[60:]) if m else np.zeros(0)
    corr=0.;prior=0.;rv=0.
    if h.law:
        from scipy.stats import multivariate_normal as norm,multivariate_t as stud
        r=res-Z@c
        j=0
        while j<h.nGaia:
            v=j+1+int(j+1<h.nGaia and h.data[j+1,9]>0);a=r[j:v];M=S[j:v,j:v]
            corr+=stud.logpdf(a,shape=M,df=4)-norm.logpdf(a,cov=M)
            j=v
    if h.close:
        sv=np.linalg.svd(b[7:11].reshape(2,2),compute_uv=False)
        prior=math.log(3./(199.*np.log(h.meta[1]/h.meta[0])*T**2*sv[0]**2*(sv[0]**2-sv[1]**2)))+p[28]
    if len(h.rv):
        t,v,s,j=h.rv.T;u=v-displacement(t,p,h.model,0)[1][:,2]*KV
        for n in range(len(h.src)):
            a=u[j==n];w=1./(s[j==n]**2+p[49+n]**2)
            rv-=.5*((len(a)-1)*math.log(T)-np.log(w).sum()+np.log(w.sum())+sum(w*(a-np.average(a,weights=w))**2))
    return chi,g,x,b,c,corr,rv,prior,g+corr+rv+prior
def run(cases,n):
    out=[];rng=np.random.default_rng(1234567)
    for k in cases:
        for j in range(4):
            h=Extended(k,j);mx=np.zeros(9);count=0
            for _ in range(5000):
                z=rng.uniform(.03,.97,h.dim)
                a,p,o=h.get(z)
                if a<-1.e80:continue
                r=reference(h,p)
                b=[o[0],o[1],o[10:10+h.K],o[30:30+h.K],o[62:],o[49],o[9],o[8],a]
                v=np.array([np.max(np.abs(x-y),initial=0.) for x,y in zip(r,b)])
                assert max(v)<5.e-5,(k,j,v,a)
                mx=np.maximum(v,mx);count+=1
                if count==n:break
            assert count==n
            out.append(dict(case=k,j=j,n=count,nA=sum(h.data[:h.nGaia,7]==0),nB=sum(h.data[:h.nGaia,7]!=0),
                            nHip=h.nhip,nV=len(h.rv),extra=h.extra,dim=h.dim,max_diff=max(mx),
                            **dict(zip('chi gauss fit draw aux corr vel prior score'.split(),mx))))
        print(k,max(u['max_diff'] for u in out[-4:]),flush=True)
    return out
if __name__=='__main__':
    tests=['hd221356-ground-hip-angle-nss','hd221356-ground-hip-nss-t','hd89744-ground-hip','hd89744-ground-hip-angle-known',
        'hd89744-ground-hip-global-older','hd89744-ground-hip-nasa-t','hd221356-ground','2m0219-yearA','2m0219-nss-t',
        '2m0219-angle-longA','2m0219-angle-nss','j1707-angle-nss','j1707-nss-t','sips-angle','delorme-angle','g210-angle-rvs',
        'j1520-angle','l347-angle-t','scr83-angle','j0915-angle','g196-angle','g203-angle-rvs','futau-angle']
    write(P/sys.argv[1],run(tests if len(sys.argv)<4 else sys.argv[3].split(','),int(sys.argv[2])))

