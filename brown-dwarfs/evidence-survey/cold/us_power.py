"""Most optimistic discrimination when the full displacement is specified.

This conditions on a real image- and scan-constrained system's geometry,
PSF width, light ratio and jitter, and is given the orbit to look for.
Only regenerate measurement noise and the linear nuisance parameters.
A known-signal one-sided test bounds the power available in a blind search
at the same size under the Gaussian noise and stated nuisance assumptions.
"""
from us_short import *
from scipy.special import ndtr,ndtri
def run(rep,k=11):
    D0=Data();s=D0
    # Linear parameters integrated as for the real observations.
    metric=Metric(s)
    t,z,d=series('main')
    C=np.diag(d*d)+.6**2*np.outer([0,1,1,1],[0,1,1,1])
    W=np.linalg.inv(C)
    with np.load(PATH/f'physical_full_{rep}.npz')as a:
        h=a['orb'];b=a['beta']
    rng=np.random.default_rng(2421+rep)
    U=qmc.Sobol(8,seed=4920+rep).random_base2(k)
    n=len(U);j=(U[:,0]*len(h)).astype(int)
    f,light,sig,jitter=b[j,:4].T
    dm0=h[j]
    proj=project(predict(dm0,s.t),s.U)
    y0=scene(s,proj,f,light,sig)
    # Use the actual jitter at each noise anchor rather than a mean.
    ranks=np.argmin(abs(metric.j[None]-jitter[:,None]),axis=1)
    assert np.max(abs(metric.j[ranks]-jitter))<1.e-9
    L=metric.lam[ranks]
    def snr(a):
        x=a@metric.W.T
        return np.sum(L*x*x,axis=1)
    def power(t):return ndtr(np.sqrt(t)-ndtri(.99))
    def compare(t):return ndtr(np.sqrt(t)*.5)
    out=[]
    for mass in (20.,49.,80.):
        A=np.full(n,mass)
        for m in (1.,3.,5.,10.,13.):
            if m>=mass*.5:continue
            for lo,hi in ((.50,40.),(2.,300.),(.5,2.),(2.,10.),(10.,40.),(40.,100.),(100.,300.),(300.,300.)):
                B=U[:,1:].copy();B[:,1]=np.log(m)/np.log(13.)
                par,sm,a,_=orbit(B,A,'big',lo,hi)
                x=predict(par,np.r_[s.t,s.tim])
                v=project(x[:,:s.N],s.U)
                img=x[:,s.N:]
                # Put the same sky wobble on B, and its negative on Aa.
                # The wide relative measurements are exactly the same.
                bb=scene(s,proj,f,light,sig,ub=v)
                aa=scene(s,proj,f,light,sig,ua=-v)
                assert np.array_equal(bb[:,s.w],aa[:,s.w])
                close=np.sum(img*(W@img),axis=(1,2))
                dB=snr(bb-y0);dA=snr(aa-y0)+close;dAB=snr(bb-aa)+close
                aux=dict(rep=rep,n=n,massB=mass,mass=m,lo=lo,hi=hi,
                    pDetect=np.mean(power(dB)),pMirror=np.mean(power(dA)),pClass=np.mean(compare(dAB)),pTest=np.mean(power(dAB)),
                    pClassGaiaWide=np.mean(compare(dAB-close)),pBetter90=np.mean(compare(dAB)>.90))
                for name,x0 in dict(ang=a,snrB=np.sqrt(dB),snrStar=np.sqrt(dA),prob=power(dB),assign=compare(dAB)).items():
                    qstats(aux,name,x0,np.full(n,1./n))
                out.append(aux)
    save(RES/f'power_{rep}.csv',out)
    print(rep,n,len(out),flush=True)
if __name__=='__main__':run(int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
