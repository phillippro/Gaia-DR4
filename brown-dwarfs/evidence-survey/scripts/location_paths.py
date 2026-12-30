"""Independent integration between the two assignments of the same apparent orbit.

A nested run supplies the population at one end only. Use the physical unit
cube after undoing its auxiliary transformation for inclination. The phase
and frequency moves in links.transit are reversible transformations in the
unit coordinate for log period, even in a restricted period interval.
"""
from field_location import *
from links import transit
from scipy.special import ndtr,ndtri
from itertools import permutations
class Endpoint:
    def __init__(self,m,chart,scale,window):
        self.n=m.nw;self.m=m
        self.p=sample.Posterior(m,'B',scale,chart=chart)
        self.cut=adjust(self.p,window)
    def evaluate(self,u,i,j):
        pin(self.m,i,self.cut);a=self.p.batch(u)
        pin(self.m,j,self.cut);b=self.p.batch(u)
        # Every link uses the same geometric prior and wide-state transform.
        ok=np.isfinite(a)
        if np.any(ok!=np.isfinite(b)):raise ArithmeticError((i,j,int(np.sum(ok!=np.isfinite(b)))))
        r=np.full(len(u),-np.inf)
        r[ok]=b[ok]-a[ok]
        return a,r
def case(rep,window,reverse,n,moves,smoke=False):
    src=rep%2
    ms=15 if K=='206893' else 7
    start=ms if reverse else 0
    order=list(permutations([1,2,4]))[rep%6]
    if ms==15:
        slot=[3,2,1,3,0,2][rep%6];order=order[:slot]+(8,)+order[slot:]
    if reverse:order=order[::-1]
    seed=int.from_bytes(hashlib.sha256(('relocate2_'+token+window+str(rep)+'_'+str(reverse)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    ref=f'{TAG}_{window}_{src}_{start}'
    with open(D/'tables'/('locfit_'+ref+'.csv')) as fp:summary,=csv.DictReader(fp)
    path,z,m=access(which,src)
    with np.load(path) as h:chart=h['chart']
    m0=Endpoint(m,chart,z['scale'],window)
    bound=Target(sample.Posterior(m,'B',z['scale'],chart=chart),start,window,float(summary['eps']))
    with np.load(D/'outputs'/'where'/(ref+'.npz')) as h:
        assert int(h['mask'])==start and int(h['seed'])==int(summary['seed'])
        w=probability(h['lw']);ii=resamp(w,n,rng)
        U=h['u'][ii]
        V,j=bound.base(U)
        a,x=bound.batch(U,True)
        np.testing.assert_allclose(a,h['lnL'][ii],rtol=1.e-8,atol=5.e-6)
        np.testing.assert_allclose(x,h['x'][ii],rtol=1.e-9,atol=1.e-6)
        check=m0.p.batch(V)+j
        error=max(abs(a-check))
        assert error<1.e-5
    Z=ndtri(V);assert np.isfinite(Z).all()
    mark=time.time();rows=[];at=start;gain=0.
    for lag,t in enumerate(order):
        end=at^t
        Z,v,steps,left=transit(m0,Z,at,end,moves,rng)
        gain+=v
        pin(m,end,m0.cut)
        a,x=m0.p.batch(ndtr(Z),True)
        assert np.isfinite(a).all()
        U,M=m.batch(x,'B')
        q,pa,pb,L=support(x,M,m.nw,window)
        assert (q>0).all()
        p=np.exp(x[:,m.nw]);frac=np.exp(x[:,m.nw+1]);inc=x[:,m.nw+3]
        r=dict(key=key,hd=K,case=which,window=window,rep=rep,source=src,seed=seed,reverse=int(reverse),
               base=start,seq=lag,channel=t,initial=at,end=end,n=n,moves=moves,steps=steps,parents=left,
               original=len(np.unique(ii)),raw_ess=ess(w),check=error,increment=v,total=gain,
               ln_BA=(-gain if not reverse else gain),ln_end_null=float(summary['bridge'])+gain,
               mB50=np.median(M[:,5]*frac),mA50=np.median(L*frac),p50=np.median(p),p95=np.percentile(p,95),
               polar=np.mean(abs(inc)>.99),geo_A=np.mean(p<=pa),geo_B=np.mean(p<=pb),
               elapsed=time.time()-mark)
        rows.append(r);at=end
        print(rep,window,t,steps,left,end,v,gain,r['polar'],r['p50'],r['elapsed'],flush=True)
    assert at==ms-start
    lab='locpath_check_' if smoke else 'locpath_result_'
    write(lab+f'{TAG}_{window}_{int(reverse)}_{rep}',rows)
if __name__=='__main__':
    w=sys.argv[3].split(',');directions=list(map(int,sys.argv[4].split(',')))
    n,moves=map(int,sys.argv[5:7])
    ix=int(os.environ['SLURM_ARRAY_TASK_ID'])
    i,j=divmod(ix,len(w));rep,d=divmod(i,len(directions))
    if len(sys.argv)>7:rep+=int(sys.argv[7])
    case(rep,w[j],directions[d],n,moves,task=='test')
