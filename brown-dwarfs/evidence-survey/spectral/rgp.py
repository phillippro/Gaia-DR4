"""New physical fits with correlated B velocity noise.

Each comparison has matched RV noise priors, even for M0 and M1.
Damped cosines are a model of an incoherent periodic signal. They do
not assign that signal to any particular physical mechanism. Annual-time
and terrestrial-velocity kernels are alternative ways to describe calibration.
"""
import os
assert os.environ.get('CD_GP')=='1'
import free_noise as fn
from free_noise import *
from evidence import nuisance,read,column
kinds=['red','earth','annualGP','quasi','annred']
labels=['gpAmp','gpWidth','gpCycles']
class GP(fn.Noise):
    def __init__(self,v,law,j,mode,k):
        assert mode=='grouped' and k==0 and (('seg' in v)==segments)
        super().__init__(v,'broad',j,mode,k)
        self.code=code=kinds.index(law)
        self.dim+=2+int(code==3)
        self.labels=self.labels[:-6]+labels+self.labels[-6:]
        t,y,s=self.rvb
        if segments:
            from segment_gls import compress
            d,tt,yy,_=compress(v.replace('rawseg','seg'))
            np.testing.assert_array_equal(t,tt)
            b=column(d,'BERV')
        else:
            d=read('cd_earth')
            d=[r for use,r in zip(season_mask(v,column(d,'bjd_tdb')),d) if use]
            b=column(d,'bary')
            np.testing.assert_allclose(t,column(d,'bjd_tdb'),atol=1.e-5,rtol=0.)
        if code==4:
            h=nuisance('pub23','annual',(t-2460230.,y,s,b,None,None))
            self.noise=np.c_[self.noise,h]
        self.base_noise=self.noise
        V=np.diag(s*s)+self.noise@self.noise.T
        A=np.ascontiguousarray(np.r_[len(t),code,V.ravel(),t,b,32322.])
        dll.two_extras(self.ptr,-1,A.ctypes.data)
        self.earth=b
    def gp(self,u):
        a=u[self.orig+6:]
        assert len(a)==2+(self.code==3)
        lo,hi={1:(.5,20.),2:(3.,180.),3:(10.,800.)}.get(self.code,(3.,365.))
        return np.array([10.*50**a[0],lo*(hi/lo)**a[1],.3*(10/.3)**a[2] if self.code==3 else 0.])
    def noise_gls(self,u):
        z,x=super().noise_gls(u)
        a,b,c=self.gp(u)
        t=self.earth if self.code==1 else self.rvb[0]
        d=np.abs(t[:,None]-t)/b
        if self.code==2:d=365.25/np.pi*np.sin(d*b*np.pi/365.25)/b
        if self.code in (1,2):K=np.exp(-.5*d*d)
        elif self.code==3:K=np.exp(-d/c)*np.cos(2*np.pi*d)
        else:K=(1+3**.5*d)*np.exp(-3**.5*d)
        # A dense eigensystem, independent of the direct C++ Cholesky.
        w,L=np.linalg.eigh(K)
        assert w.min()>-1.e-8
        self.noise=np.c_[self.base_noise,L*np.sqrt(np.maximum(w,0.))*a]
        return z,x
def check(v):
    rng=np.random.default_rng(220295);out=[]
    for k in kinds:
        for j in range(4):
            p=GP(v,k,j,'grouped',0);r=[]
            for i in range(900):
                u=p.transform(rng.random(p.dim));l,b=p.call(u)
                if l<-1.e80:continue
                ref,sc=slow(p,u)
                a=dict(zip(p.labels,b));ref.update(dict(zip(extras,p.scale(u))));ref.update(dict(zip(labels,p.gp(u))))
                err=max(abs(l-sc),max(abs(a[z]-f) for z,f in ref.items()))
                assert err<5.e-5,(err,l,sc,k,j,a,ref)
                r.append(err)
                if len(r)==16:break
            assert len(r)==16
            out.append(dict(series=v,law=k,j=j,n=len(r),maxerr=max(r),dim=p.dim))
        print(k,out[-1],flush=True)
    save('gp_validate_'+v+'.csv',out)
if __name__=='__main__':
    fn.Noise=GP
    v=sys.argv[1]
    if sys.argv[2]=='check':check(v)
    else:
        g,r=divmod(int(sys.argv[2]),8)
        offset=int(sys.argv[4]) if len(sys.argv)>4 else 0
        fn.run(v,kinds[g],'grouped',r+4*offset,int(sys.argv[3]),0)
