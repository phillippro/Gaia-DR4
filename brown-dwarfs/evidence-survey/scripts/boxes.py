"""Direct integration of orbital alternatives using the smaller model.

Each low-discrepancy block selects points from a weighted smaller-model
posterior, draws an independent orbit, and transports the original *wide*
variables with the conditional map. Ratio weights include both transport
Jacobians. For mass in Jupiter units, a constant reference ratio is used
solely for this map. Re-evaluate the physical model with the actual ratio
m / M_B. Thus M_B remains a free parameter. The joint transform is block
triangular in (log m, wide state) and log m - log M_B has unit Jacobian in
log m at fixed physical wide state.

Independent checks include empirical posterior ESS, tails of the weights,
eight scrambled nets, a common-transport identity in the low-mass limit,
and repeated smaller-model runs. These ratios average over stated prior
intervals. They cannot be interpreted as recovery efficiencies.
"""
from conditional_cells import *
from scipy.stats import qmc
periods=[10.,30.,100.,300.,1000.]
ranges={'fraction':[.01,.03,.1],'mass':[.1,.2,.4,.8,1.5]}
def options():
    v=[('206893',case,unit) for unit in ('fraction','mass') for case in ('season','newseason','new','order6')]
    v+=[('190406','season','fraction'),('174429','default','fraction'),('182488','default','mass'),
        ('72946','season','mass'),('190406','season','mass'),('4747','default','mass')]
    return v
def blocks(q,p,w,V,net,unit,m0,j):
    k=p.n+7*j;g=net.copy()
    a,b=ranges[unit][0],ranges[unit][-1]
    m=a*np.exp(np.log(b/a)*g[:,2])
    f=m/m0 if unit=='mass' else m
    g[:,2]=np.log(f/.001)/np.log(100.)
    ix=np.searchsorted(np.cumsum(w)/w.sum(),net[:,0])
    v=V[ix];u=insert(v,g[:,1:],j,p.n)
    y,X=q.batch(u,True)
    sky=13 if p.n==16 else 7
    ok=np.isfinite(y)
    if unit=='mass':
        score=q.m.batch(X[ok],q.h,False)[0]
        X[ok,k+1]=np.log(m[ok]/X[ok,sky])
        true=q.m.batch(X[ok],q.h,False)[0]
        assert np.all(score>-1.e90) and np.all(true>-1.e90)
        y[ok]+=true-score
    P=10.*100.**g[:,1]
    np.testing.assert_allclose(P[ok],np.exp(X[ok,k]),atol=1.e-8)
    fm=np.exp(X[ok,k+1]);mm=fm*X[ok,sky]
    np.testing.assert_allclose(mm if unit=='mass' else fm,m[ok],atol=1.e-8)
    return y,ix,m,P,X
def test(p,V,w,j):
    q=Posterior(p.m,HOSTS[j+2],scale=p.s,chart=p.chart)
    rng=np.random.default_rng(54303)
    v=V[resamp(w,64,rng)]
    augment=rng.uniform(size=(len(v),7));augment[:,1]=-7.
    u=insert(v,augment,j,p.n)
    r,X=q.batch(u,True);a,Z=p.batch(v,True)
    np.testing.assert_allclose(r,a,atol=3.e-6,rtol=1.e-9)
    np.testing.assert_allclose(np.delete(X,np.arange(p.q,p.q+7),axis=1),Z,rtol=1.e-8,atol=1.e-7)
    backup=p.m.batch(X,q.h,False)[0]-p.m.batch(Z,p.h,False)[0]
    assert np.max(abs(backup))<1.e-5
    return max(abs(r-a))
def calculate(task,exponent=15,nblocks=8,tag='main'):
    start=time.time()
    i=task//6;rep=(task//2)%3;j=task%2;k,case,unit=options()[i]
    seed=137130+task*3101+exponent*23
    r=np.random.default_rng(seed)
    p,V,w,X,M,lo,sl=configure(k,case,j,rep)
    m0=w@M[:,5];diff=test(p,V,w,j)
    # Matching the scale and chart reduces variance when the orbit is tiny.
    q=Posterior(p.m,HOSTS[j+2],scale=p.s,chart=p.chart)
    use=w>1.e-15;w=w[use]/w[use].sum();V=V[use];base=p.batch(V)
    assert np.isfinite(base).all()
    us=[];N=2**exponent*nblocks
    for idx in range(nblocks):
        net=qmc.Sobol(8,scramble=True,seed=int(r.integers(2**31))).random_base2(exponent)
        # Reshuffle posterior rows to avoid correlations with nested ordering.
        h=r.permutation(len(w))
        tau,y,m,P,Y=blocks(q,p,w[h]/w[h].sum(),V[h],net,unit,m0,j)
        d=tau-base[h[y]]
        assert not np.isnan(d).any()
        f=np.exp(Y[:,p.q+1]);mass=f*Y[:,13 if p.n==16 else 7]
        us.append(np.c_[d,h[y],m,P,f,mass,np.full(len(y),idx)])
        print(k,case,j,unit,idx,round(logsumexp(d)-np.log(len(d)),4),round(ess(probability(d))),round(time.time()-start,2),flush=True)
    d,ix,m,P,f,mass,block=np.vstack(us).T;ix=ix.astype(int);block=block.astype(int)
    rows=[]
    def cell(a,b,low,high,variant='grid'):
        z=(m>=a)&(m<b)&(P>=low)&(P<high)
        area=np.log(b/a)/np.log(ranges[unit][-1]/ranges[unit][0])*np.log(high/low)/np.log(100.)
        g=d[z];r=probability(g)
        parent=np.bincount(ix[z],weights=r)
        sums=np.bincount(block[z],weights=r,minlength=nblocks)
        val=logsumexp(g)-np.log(N*area)
        serr=sums.std(ddof=1)*np.sqrt(nblocks)
        u=dict(hd=k,case=case,baseline=j,rep=rep,scale=unit,cell=variant,lo=a,hi=b,lowP=low,highP=high,
               n=N,ncell=z.sum(),expected=N*area,lnBF=val,log_se=serr,ess=ess(r),ess_parent=ess(parent),
               max_weight=max(r),max_parent=max(parent),max_block=max(sums),near_boundary=r@(f[z]>.1),
               median_m=quant(mass[z],r,.5),median_f=quant(f[z],r,.5),
               null_error=diff,m0=m0,base_size=ess(w),seed=seed,fit_seed=sl,nblocks=nblocks,
               sec=time.time()-start)
        u['supported']=int(min(ess(r),ess(parent))>100 and max(parent)<.04 and serr<.15)
        rows.append(u)
    for a,b in zip(ranges[unit],ranges[unit][1:]):
        for low,high in zip(periods,periods[1:]):cell(a,b,low,high)
        cell(a,b,10.,1000.,'all')
        if k=='206893':
            for l,h in ((263.7105,291.4695),(470.,540.)):cell(a,b,l,h,'window')
    cell(ranges[unit][0],ranges[unit][-1],10.,1000.,'total')
    np.testing.assert_allclose(sum(np.exp(v['lnBF'])*v['expected']/N for v in rows if v['cell']=='grid'),np.exp(rows[-1]['lnBF']))
    write('boxes_'+tag+'_%03d'%task,rows)
    print('done',task,round(time.time()-start,2),flush=True)
if __name__=='__main__':calculate(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
