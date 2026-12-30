"""Randomized integration with conditional importance proposals and normalized
noise priors. For each randomized Sobol noise point, draw an independently
scrambled net for the nonlinear parameters. Compare external seed replicas and
a continuous-hyperparameter nested integration before interpreting small odds.
"""
from measure import *
from adapt import design
def stats(m,h,X,V,A,w):
    key={}
    def store(name,y):
        for k,r in zip([5,16,50,84,95],wquant(y,w,[.05,.16,.5,.84,.95])):key[name+str(k)]=r
    store('MB',X[:,7]);store('ma',X[:,6]);store('parallax',X[:,8]);store('zratio',abs(X[:,4]))
    store('axis',V[:,0]);store('ecc',V[:,1]);store('peri',V[:,0]*(1.-V[:,1]))
    for i,s in enumerate(['gray','other','group','velocity','white'][:m.nnoise]):store(s,A[:,i])
    key.update(high_e=w@(V[:,1]>.95),large_axis=w@(V[:,0]>1500.),positive=w@(X[:,4]>0))
    stable=np.ones(len(X),bool)
    for j,side in enumerate(h):
        y=2+j*3;z=10+7*j
        p,mass,angle=V[:,y:y+3].T
        eccentric=X[:,z+2];ci=X[:,z+3]
        k=side+str(j)
        speed=TAU*angle*AU/(X[:,8]*p*86400.)*np.sqrt((1.-ci*ci)/(1.-eccentric**2))
        total=X[:,6] if side=='A' else X[:,7]/M
        apo=np.cbrt(total*(p/Y)**2)*(1.+eccentric)
        cut=V[:,0]*(1.-V[:,1])*(.30 if side=='A' else .4*np.cbrt(X[:,7]/(3.*M*X[:,6])))
        stable&=apo<cut
        for tag,v in [('P',p),('mass',mass),('alpha',1.e3*angle),('e',eccentric),('K',speed)]:
            store(k+tag,v)
        key[k+'_feasible']=w@(apo<cut)
        key[k+'_year']=w@((p>340.)&(p<390.))
        key[k+'_below100']=w@(p<100.)
        key[k+'_under1']=w@(mass<1.)
    key['stable_support']=w@stable
    if m.cc:
        key['axis_test']=w@(V[:,0]*X[:,8]<np.linalg.norm(m.d['cc'])/4.)
    return key
def sortqmc(task,case='base',tag='pilot',m0=9,m1=8):
    i=task%5;j=task//5%5;rep=task//25
    t=time.time();h=hosts[j];m=Short(keys[i],case)
    seed=383950+rep*5000+task+sum(k*ord(c) for k,c in enumerate(case))
    n=2**m0;b=2**m1
    rng=np.random.default_rng(seed+100003)
    if tag=='pilot':
        noise=np.exp(m.lo+m.span*qmc.Sobol(m.nnoise,scramble=True,seed=seed).random_base2(m0))
        proposal=np.zeros(n)
    else:
        seed+=sum((r+1)*ord(l) for r,l in enumerate(tag))*2027
        rng=np.random.default_rng(seed+100003)
        noise,proposal=design(m,i,rng,m0,typ=int(tag!='prior'))
        m.cauchy=tag!='prior'
    records=[];num=0;peak=-np.inf
    # Independent scrambled Sobol designs given each outer noise draw.
    for l,a in enumerate(noise):
        U=qmc.Sobol(m.dim(h),scramble=True,seed=rng).random_base2(m1)
        x,v,z=m.draw(a,U,h)
        z-=proposal[l]
        num+=sum(z>-1.e60)
        peak=max(peak,z.max())
        ok=z>peak-65.
        if ok.any():records.append((x[ok],v[ok],z[ok],np.full(sum(ok),l,int)))
    XX,VV,LW,ix=[np.concatenate(u) for u in zip(*records)]
    ok=LW>peak-60.
    XX=XX[ok];VV=VV[ok];LW=LW[ok];ix=ix[ok]
    A=noise[ix]
    den=logsumexp(LW)
    prob=np.exp(LW-den)
    qi=np.bincount(ix,weights=prob,minlength=n)
    vals=stats(m,h,XX,VV,A,prob)
    prefix=f'{tag}_{case}_{task:03d}'
    path=O/prefix
    O.mkdir(parents=True,exist_ok=True)
    if tag=='pilot':
        np.savez_compressed(path,x=XX,meta=VV,lw=LW-den,a=A,idx=ix)
    else:
        # Retain region sums before resampling. Keep a bounded posterior
        # sample on the cluster for predictive and omission checks.
        v=(np.arange(24000)+rng.uniform())/24000.
        choose=np.searchsorted(np.cumsum(prob)/prob.sum(),v)
        np.savez_compressed(path,x=XX[choose],meta=VV[choose],a=A[choose],
              idx=ix[choose],which=choose,contribution=qi,lnZ=den-np.log(n*b))
    rec=dict(target=m.k,index=i,j=j,case=case,method=tag,rep=rep,seed=seed,exponent_noise=m0,exponent_cond=m1,N=n*b,
             valid=num,kept=len(prob),lnZ=den-np.log(n*b),ess=1./(prob@prob),noise_eff=1./(qi@qi),
             maxweight=prob.max(),peak_noise=qi.max(),sec=time.time()-t,**vals)
    print(prefix,{k:round(rec[k],4) for k in ['lnZ','ess','noise_eff','maxweight','peak_noise','sec']},flush=True)
    write(prefix,[rec])
def main(i,case='base',tag='pilot',n=9,b=8,reps=1):
    for r in range(int(reps)):sortqmc(int(i)+25*r,case,tag,int(n),int(b))
if __name__=='__main__':main(*sys.argv[1:])
