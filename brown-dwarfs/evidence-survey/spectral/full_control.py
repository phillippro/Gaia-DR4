"""Independent integration checks for the CD-35 2722 joint search.
Each law uses the identical masses, maximum mass ratio and astrometric
likelihood. For the broad search the proposal is stratified in period, with
all intervals included and corrected back to 10 to 800 days, log uniform.
'astro' removes all velocities of B. 'locked' fixes exactly half a year.
"""
from functools import lru_cache
from evidence import nuisance,data as spectra,proposal
from restricted import *
laws=['broad','annual','seasons','astro','locked','BERV','flex','astfocus']
def define(law):
    opts=0
    if law in ('broad','annual','seasons','astro','BERV','flex','atmos'):opts|=4
    if law in ('astro','astfocus'):opts|=16
    if law=='locked':opts|=32
    return opts
def period(law,u):
    z=define(law)
    if z&32:return 365.25/2.,0.
    if not (z&4):return 150.*(200./150.)**u,0.
    if z&16:return 10.*80.**u,0.
    t,q=proposal(np.array([u]),[10,104,123,150,164,178,194,270,380,800],[.15,.075,.035,.05,.49,.06,.035,.065,.04])
    return t[0],q[0]
def columns(law):
    if law=='atmos':raise ValueError('Per-night line metrics require a segment extraction')
    if law in ('annual','seasons','BERV','flex'):
        src=spectra('pub23')
        np.testing.assert_allclose(src[0],T-2460230.,rtol=0.,atol=1.e-8)
        np.testing.assert_allclose(src[1],V)
        return np.ascontiguousarray(nuisance('pub23',law,src))
    return np.empty((len(T),0))
@lru_cache(None)
def norm(law,massive,rep=0):
    z=define(law)
    if not (z&36):return prior_norm('E',massive,rep)
    # Joint acceptance probability of the mass-ratio cut. The input
    # systems already condition on the same valid stellar and BD masses.
    u=qmc.Sobol(8,scramble=True,seed=718031+rep).random_base2(19)
    M=(.48 if massive else .43)+.05*ndtri(u[:,7]);m=(37. if massive else 31.)+8.*ndtri(u[:,0])
    ok=(m>5)&(m<90)&(m/MJ/M<.35)&(M>.12)&(M<.9)
    p=np.zeros((len(u),3));p[:,0]=365.25/2. if z&32 else 10.*80.**u[:,1]
    p[:,2]=.6*u[:,3]
    g=np.zeros((len(u),4));g[:,0]=np.sqrt(-2.*np.log(u[:,4]))*250.
    q=efrac(p,g,m,'E')
    return np.sqrt(np.maximum(0.,1.-(11.*q[ok])**2)).mean()
def reference(p,mat,x,jb):
    # The reference integrates the nuisance columns in a dense covariance
    # matrix, independently of the weighted sufficient statistics in C++.
    if p.blind:
        return np.zeros(1),np.array([np.eye(2)]),np.zeros((1,2))
    T,V,S=p.rvb
    X=np.c_[p.noise,mat[0]]
    ell=direct(V,S,jb,X)
    Z=mat[0]
    Q=np.linalg.inv(np.diag(S**2+jb**2)+p.noise@p.noise.T)
    N=Q.sum(0)
    Q-=np.outer(N,N)/N.sum()
    L=np.linalg.cholesky(np.eye(Z.shape[1])+Z.T@Q@Z)
    k=np.linalg.solve(L,Z.T@Q@V)
    return np.array([ell]),L[None],k[None]
def validate(cat):
    import pair_fit as m
    records=[];rng=np.random.default_rng(21945751)
    for law in ['main']+laws:
        for j in [0,1,2,3]:
            case='first_loose' if j%2 else 'both_mid'
            p=m.Both(case,j,cat,law);err=[]
            for i in range(3000):
                x=p.transform(rng.random(p.dim));v,y=p.call(x)
                if v<-1.e80:continue
                a=dict(zip(p.labels,y));ref,t=m.slow(p,x)
                d=max(abs(v-t),max(abs(a[k]-r) for k,r in ref.items()))
                assert d<1.e-5,(law,j,ref,v,t,d)
                err.append(d)
                if len(err)>=8:break
            assert len(err)==8
            e=abs(norm(law,False,1)-p.np0)
            assert e<.001
            records.append(dict(cat=cat,law=law,j=j,worked=len(err),err=max(err),norm=p.np0,diff=e))
        print(law,max(r['err'] for r in records),flush=True)
    save('joint_control_'+cat+'.csv',records)
if __name__=='__main__':validate(sys.argv[1])
