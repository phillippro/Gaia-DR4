"""Change Kepler predictions to direct interacting trajectories by posterior importance sampling.
The balance heuristic uses a mixture of two translated copies of the Kepler posterior.
This is an accuracy test. Low effective sample size or inconsistent replicates invalidate it.
"""
from trajectory import *
from condition import design,reference_noise
from scipy.special import logsumexp
def translation(m):
    x,L,W,Q,*_=design(m)
    if not m.known:return x,np.zeros_like(x),0.,0.
    def resid(z):
        return np.r_[W@(m.predict(z)[0]-m.predict(x)[0]),(z[12]-x[12])/m.d['sma']]
    dx=np.maximum(abs(x),1.)*1.e-6
    J=np.column_stack([(resid(x+p)-resid(x-p))/(2*h) for p,h in zip(np.diag(dx),dx)])
    N0=m.predict(x)[0]
    def actual(u):
        d=direct(m,u,'')-N0
        return np.r_[W@d,(u[12]-x[12])/m.d['sma']]
    base=actual(x);delta=-np.linalg.lstsq(J,base,rcond=None)[0]
    r=actual(x+delta)
    return x,delta,float(np.linalg.norm(base)),float(np.linalg.norm(r))
def targets():
    return [('206893',j,'science') for j in (0,1,2,3,4)]+[('206893',j,'fixed') for j in (1,2,3,4)]+[
        (k,j,'science') for k in ['190406','4747','72946','984','182488'] for j in (1,2,3)]
def dynamic(k,j,case,n,seed,folders=None):
    m=Model(k);h=HOSTS[j];end=m.nw+7*len(h)
    X,M,w,z,_,_=load(k,j,folders or (['fixed'] if case=='fixed' else ['main','slice']))
    rng=np.random.default_rng(seed);ii=resamp(w,n,rng)
    start=time.time();x0,delta,base,rem=translation(m)
    mix=.75 if m.known else 0.
    check(m,X[ii[:6]],h)
    lw=np.full(n,-np.inf);drift=np.full(n,np.nan);bad=np.zeros(n,int)
    shift=(rng.random(n)<mix)
    for count,i in enumerate(ii):
        u=X[i].copy()
        if shift[count]:u[:m.nw]+=delta
        noise=u[end:];p=u[:end]
        L,K=m.score(p,h,noise)
        if L<-1.e90:bad[count]=1;continue
        if m.known:
            r=p.copy();r[:m.nw]-=delta
            L0=m.score(r,h,noise)[0]
            den=np.logaddexp(L+np.log(1.-mix),L0+np.log(mix))
        else:den=L
        try:y=direct(m,p,h)
        except (rebound.Encounter,rebound.Escape):
            bad[count]=2;continue
        W,ld=m.whiten(noise)
        pred=m.predict(p,h)[0]
        rk=W@(pred-m.y);rn=W@(y-m.y)
        assert np.isclose(rk@rk,K[14:17].sum(),rtol=1.e-7,atol=.00001)
        assert np.isclose(ld,K[17:20].sum(),rtol=1.e-8,atol=.00001)
        if not np.all(np.isfinite(rn)):raise ValueError('nonfinite prediction')
        lw[count]=L-den+.5*(rk@rk-rn@rn)
        drift[count]=np.linalg.norm(rn-rk)
        if count%200==0:print(k,j,case,count,round(time.time()-start,1),flush=True)
    v=probability(lw);value=logsumexp(lw)-np.log(n)
    chunks=[logsumexp(a)-np.log(len(a)) for a in np.array_split(lw,8)]
    summary=dict(hd=k,model=j,case=case,n=n,seed=seed,base_logz=z,delta=value,logz=z+value,
        ess=ess(v),max_share=v.max(),bad_parameters=(bad==1).sum(),encounters=(bad==2).sum(),unique=np.unique(ii).size,
        chunk_se=np.std(chunks,ddof=1)/np.sqrt(len(chunks)),drift50=np.nanmedian(drift),drift95=np.nanpercentile(drift,95),
        baseline_shift=base,shifted=rem,version=rebound.__version__,seconds=time.time()-start)
    if 'B' in h:
        period=M[ii,8+3*h.index('B')]
        summary.update(p470_540=v@((period>=470)&(period<=540)),near277=v@(abs(period/277.59-1.)<.05))
    print('DONE',summary,flush=True)
    return summary,dict(ix=ii,lw=lw,drift=drift,bad=bad,delta=delta,shift=shift)
def go(i,n=1024,rep=0):
    k,j,case=targets()[i]
    if i==0:audit()
    r,raw=dynamic(k,j,case,n,71900+i+100*rep)
    fn=f'nbody_{i:02d}_{rep}'
    write(fn,[r]);p=O/'nbody';p.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(p/(fn+'.npz'),**raw)
if __name__=='__main__':go(*[int(x) for x in sys.argv[1:]])

