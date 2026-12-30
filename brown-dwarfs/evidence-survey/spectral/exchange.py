"""Swap an exact relative signal from B to A in the absolute scans.
This is a diagnostic on the angular coordinates alone, conditional on
the same spectroscopic likelihood. It is not a physical A-only model.
The fitted A velocity belongs to an independently possible A planet.
Each intermediate fraction refits the wide binary and the small orbit.
"""
from pair_fit import *
from scipy.special import expit
from scipy.optimize import brentq
assert general and os.environ['CD_MASKS']=='1'
def test(cat):
    rng=np.random.default_rng(8146943);out=[]
    for law in ('main','broad','astro','annual'):
        for j in (2,3):
            p=Both('first_loose',j,cat,law)
            for k in [0,1,2,4,6,8]:
                p.flag=j|fc.define(law)|(k<<9)
                err=[]
                for i in range(1000):
                    u=p.transform(rng.random(p.dim))
                    l,y=p.call(u)
                    if l<-1.e80:continue
                    ans,v=slow(p,u)
                    a=dict(zip(p.labels,y));err.append(max(abs(l-v),max(abs(a[c]-n) for c,n in ans.items())))
                    if k==8:
                        p.flag=j|fc.define(law)|256
                        np.testing.assert_allclose(l,p.ll(u),atol=1.e-9,rtol=1.e-11)
                        p.flag=j|fc.define(law)|(k<<9)
                    if len(err)==6:break
                assert len(err)==6 and max(err)<1.e-5
                out.append(dict(cat=cat,law=law,model=j,fraction=k/8.,n=len(err),maxerr=max(err)))
    save('exchange_test_'+cat+'.csv',out)
    print(len(out),max(r['maxerr'] for r in out))
def locate(law,t):
    case=['first_loose','both_loose','second_loose','noG','both_mid','paired'][t//4]
    return plan(law).index(case)*8+4*((t//2)%2)+2+t%2
def run(cat,law,t,live,step=2):
    i=locate(law,t)
    for k in range(step,9,step):
        path=F/('exchange%d_two_%s_%s_%03d.npz'%(k,cat,law,i))
        if not path.exists() or not path.with_suffix('.csv').exists():one(cat,law,i,live,k)
    bridge(cat,law,t,step)
def bridge(cat,law,t,step):
    # The change of cube-to-physical coordinates varies with lambda.
    # At any lambda the corresponding GLS shift, Kepler correction and
    # Jacobian are all included. No common physical wide orbit imposed.
    i=locate(law,t);j=i%4;case=plan(law)[i//8]
    prefix='two_%s_%s_%03d'%(cat,law,i)
    p=Both(case,j,cat,law)
    edges=[]
    def score(k,x):
        p.flag=j|fc.define(law)|(k<<9)
        return np.array([p.ll(u) for u in x])
    for k in range(0,9,step):
        tag=('exchange%d_'%k if k else '')+prefix
        with np.load(F/(tag+'.npz')) as d:
            x=d['x'];w=d['w'];y=d['y'];z=float(d['logz']);f=list(d['fields'])
        assert abs(w.sum()-1.)<1.e-7 and f==p.labels
        q=score(k,x)
        assert np.isfinite(q).all()
        if k:
            a=score(k,x0)-q0;b=q-score(k-step,x)
            def ra(c):return w0*expit(a-c)
            def rb(c):return w*expit(c-b)
            r=brentq(lambda u:ra(u).sum()-rb(u).sum(),-650.,650.,xtol=1.e-10)
            def ess(p):return p.sum()**2/(p@p)
            row=dict(input=cat,law=law,case=case,model=j,rep=(i//4)%2,lo=(k-step)/8.,hi=k/8.,
                 lnZ=z,lnZ0=z0,d_nested=z-z0,d_bar=r,overlap=2.*ra(r).sum(),
                 ess_left=ess(ra(r)),ess_right=ess(rb(r)),ess=ess(w),
                 P_focus=w@((y[:,f.index('Pb')]>150.)&(y[:,f.index('Pb')]<200.)))
            for key in ['ms','alphaB','Pb','Kb','ciB','ma','Pa','alphaA','Ja']:
                for name,v in zip(['16','50','84'],quant(y[:,f.index(key)],w)):row[key+name]=v
            edges.append(row)
        q0,x0,w0,z0=q,x,w,z
    save('transfer%d_'%step+prefix+'.csv',edges)
    print(prefix,case,sum(a['d_bar'] for a in edges),sum(a['d_nested'] for a in edges),min(a['overlap'] for a in edges),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':test(sys.argv[2])
    elif sys.argv[1]=='read':bridge(*sys.argv[2:4],*map(int,sys.argv[4:]))
    else:run(*sys.argv[1:3],*map(int,sys.argv[3:]))

