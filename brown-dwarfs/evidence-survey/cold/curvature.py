"""Compare long Keplerian motion against unclosed, smooth curvature.

Nuisance-polynomial amplitudes are normalized and explicit. The priors
allow approximately a decade of low-frequency motion at a few to tens
of mas. Conclusions that depend on these widths are not orbit detections.
"""
from long_search import *
import long_search as ls
from scipy.stats import qmc
class Curve(Basis):
    def __init__(self,case,mask,extra=0):
        k,tags=parse(case)
        super().__init__(case,mask,extra)
        host=0 if 'hostA' in tags else 1
        if 'bend' in tags:
            width=6. if 'low' in tags else 60. if 'high' in tags else 20.
            self.meta[5+host]=width
            if self.K==19:
                self.meta[7+host]=width*T/6.
                # Keep the baseline for the opposite body the same as
                # for the purely quadratic model.
                self.meta[8-host]=1.e-7
            self.rebuild()
    def inspect(self,c):
        # Comparing a very large covariance (60 mas curvature columns) with
        # 25 μas errors can lose precision in dense Cholesky. Also solve the
        # full, whitened system using QR without forming normal equations.
        import check
        from scipy.linalg import solve_triangular
        a=self.eval(c);z=self.dense(c)
        X,y,C=check.design(self,self.u)
        Z=np.vstack((self.cols,np.zeros((len(y)-len(self.cols),self.extra))))
        A=solve_triangular(np.linalg.cholesky(C),np.c_[Z,X,y],lower=True)
        J=np.zeros((self.extra,A.shape[1]))
        J[:,:self.extra]=np.eye(self.extra)
        A=np.vstack((A,J))
        Q,R=np.linalg.qr(A[:,:-1]);t=Q.T@A[:,-1]
        b=solve_triangular(R,t)
        r=A[:,-1]-A[:,:-1]@b
        l=-np.log(abs(np.diag(R))).sum()-.5*(np.linalg.slogdet(C)[1]+r@r+(len(y)-self.K)*np.log(T))
        dx=max(abs(a-l),abs(self.o[0]-r@r),np.max(abs(self.o[10:10+self.K]-b[self.extra:])))
        scale=max(1.,abs(l))
        assert dx<2.e-5 and abs(l-z[-1])<1.e-5+scale*2.e-8,(self.name,a,l,z[-1],dx)
        self.check_dense=abs(l-z[-1]);self.check_scaled=self.check_dense/scale
        return dx
ls.Basis=Curve
def setup(k):
    h=int(k not in ('w01','w03','w05','w07','w13','w23','w33'))
    g=k+'-fine-deltaPi'+('' if h else '-hostA')
    return g,1<<h
def check_cases(spec):
    rng=np.random.default_rng(78342);rows=[]
    for k in spec:
        c,m=setup(k)
        for tags in ['-bend','-bend-jerk','-bend-jerk-high','-bend-low']:
            for e in [0,m]:
                h=Curve(c+tags,e)
                data=[(h.inspect(x),h.check_dense,h.check_scaled)for x in rng.random((4,h.npar))]
                err,dense,scaled=np.max(data,axis=0)
                rows.append(dict(case=c+tags,m=e,err=err,dense=dense,rel=scaled))
    write(HERE/'check_curve.csv',rows);print(len(rows),max(v['err']for v in rows))
def compare(c,r,n):
    # Properly normalized null terms are cheap and only two dimensional.
    # Integrate the logarithmic jitter variables using deterministic product
    # quadrature. Check the integral at two independent resolutions.
    h=Curve(c,0);assert h.npar==2
    out=[]
    for M in [n,n+37]:
        u,w=np.polynomial.legendre.leggauss(M)
        Z=np.column_stack([a.ravel() for a in np.meshgrid((u+1.)*.5,(u+1.)*.5)])
        y=np.fromiter((h.eval(t)for t in Z),float,len(Z))
        lr=(np.log(w*.5)[None,:]+np.log(w*.5)[:,None]).ravel()+y
        L=logsumexp(lr);q=np.exp(lr-L)
        v=dict(case=c,n=M,logz=L,peak=max(y))
        for i,j in enumerate('AB'):qstats(v,'sigma'+j,q,.006*np.exp(9.*Z[:,i]))
        out.append(v)
    S.mkdir(exist_ok=True,parents=True)
    write(S/f'flex_{c}.csv',out)
    print(c,L,L-out[0]['logz'],flush=True)
def main():
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    task=sys.argv[1];spec=sys.argv[2].split(',')
    if task=='check':return check_cases(spec)
    if task=='null':
        k=spec[i%len(spec)]
        c,m=setup(k)
        # Reuse the same null reference for the three independent physical
        # widths. Each comparison uses identical offsets and epoch masks.
        for tags in ('','-bend-low','-bend','-bend-high','-bend-jerk-low','-bend-jerk','-bend-jerk-high'):
            compare(c+tags,0,int(sys.argv[3]))
    elif task=='both':
        j,kind=divmod(i,2)
        k=spec[j%len(spec)];r=j//len(spec)
        c,m=setup(k)
        one(c+('-bend-jerk' if kind else '-bend'),m,r,int(sys.argv[3]))
    else:raise ValueError(task)
if __name__=='__main__':main()
