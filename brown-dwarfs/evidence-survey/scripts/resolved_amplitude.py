"""Refit a non-negligible wobble under *identical* size and shape priors.
For each wide solution, q is the equivalent mass fraction on B. Toggling
the four linkage bits changes the attribution of its exact apparent wobble.
Only masks 0 (B) and 15 (A) are physical endpoints. Masks 1 and 4 isolate
the information added by Gaia and stellar velocities relative to mask 0.
"""
from links import *
import sample
# Quoted conditional odds use the same solid angle, period and fractional
# mass prior on both sides. Evaluate the implied A mass without imposing a
# posterior threshold on it; report how much exceeds 13 MJ in each branch.
qlo=.012;qhi=.026
CASES=[
 ('206893','fixed277',True),('206893','segment_470_540',True),
 ('206893','segment_90_110',True),('190406','segment_90_110',True),
 ('4747','segment_90_110',True),('72946','segment_90_110',True),
 ('984','segment_90_110',False),('182488','segment_90_110',False),
 ('13724','segment_90_110',False)]
masks=[0,15,1,4]
def details(ix):
    rep,t=divmod(ix,4*len(CASES))
    group,n=divmod(t,4);return rep,group,masks[n],CASES[group]
def dataset(k,annual):
    p=config(k)
    if annual:p.update(era=True,free_era=True)
    return p
class Signal(sample.Posterior):
    mask=0
    def __init__(self,m,h,*args,**kw):
        super().__init__(m,h,*args,**kw)
        if h=='B':
            self.zero[1]=np.log(qlo);self.span[1]=np.log(qhi/qlo)
        setlinks(m,self.mask)
def verify():
    checks=[]
    for group,(k,pr,season) in enumerate(CASES):
        if season!=(os.environ.get('BD_LINKS')=='flex'):continue
        d=dataset(k,season);m=Model(k,data=d)
        s=Signal(m,'B',1.,pr)
        U=np.random.default_rng(75336+group).uniform(.37,.63,(48,s.dim))
        L,X=s.batch(U,True)
        X=X[np.isfinite(L)]
        assert len(X)>0 and np.all((np.exp(X[:,m.nw+1])>qlo)&(np.exp(X[:,m.nw+1])<qhi))
        err,dll=validate(m,X[:6])
        for mask in masks:
            setlinks(m,mask)
            checks.append(dict(group=group,k=k,mask=mask,error=err,logl=dll,chart=s.verify()))
        print(group,k,checks[-1],flush=True)
    write('sized_checks_'+os.environ['BD_LINKS'],checks)
def fit(ix):
    rep,group,mask,(k,pr,annual)=details(ix)
    assert annual==(os.environ.get('BD_LINKS')=='flex')
    sample.Posterior=Signal;Signal.mask=mask
    sample.run(k,2,1222401+ix,[600,780,1080][rep],['rwalk','rslice','rwalk'][rep],
          [1.,.93,1.08][rep],pr,None,'signal%02d_%02d'%(group,mask),.054,76+rep*10,data=dataset(k,annual))
def collect(group):
    k,pr,annual=CASES[group]
    m=Model(k,data=dataset(k,annual))
    z=dict();rows=[];paths=[]
    for mask in masks:
        folder='signal%02d_%02d'%(group,mask)
        X,M,w,b,Z,E=load(k,2,[folder],2)
        d=orbit_values(X,M,'B',m.nw,0)
        f=np.exp(X[:,m.nw+1]);u=scale(X,m.nw);mass=u*f
        np.testing.assert_allclose(d['m'],f*M[:,5])
        assert abs(max(f)-qhi)<.004 or max(f)<=qhi+1.e-12
        assert min(f)>=qlo-1.e-9 and max(f)<=qhi+1.e-9
        a=dict(k=k,group=group,annual=int(annual),preset=pr,mask=mask,lnZ=b,delta=b-z.get(0,b),
            weight_13=w@(mass>13.),ess=ess(w),spread=np.ptp(Z),se=np.linalg.norm(E)/len(E),nrep=len(Z))
        for i,v in enumerate(Z):a['lnZ'+str(i)]=v
        for p,v in [('p',d['p']),('mB',d['m']),('mA',mass),('alpha',d['alpha']),('K',d['K']),('e',d['e']),('sin_i',np.sqrt(1.-X[:,m.nw+3]**2)),('image',X[:,m.nw+7])]:
            for lab,val in zip(['16','50','84'],quant(v,w,[.16,.5,.84])):a[p+lab]=val
        rows.append(a);z[mask]=b
    # The common zero-amplitude hypothesis already exists for this noise
    # model. Its evidence is constant across all the imposed wobble ranges.
    base={'206893':['scale00'],'190406':['scale12'],'72946':['scale16'],'4747':['scale20'],
          '13724':['supplement']}.get(k,['main','slice'])
    _,_,_,b,Z,E=load(k,0,base,2)
    for r in rows:r.update(null=b,ln_vs_null=r['lnZ']-b)
    write('sized_%02d'%group,rows)
    print(group,k,z,b)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify()
    elif sys.argv[1]=='collect':collect(int(sys.argv[2]))
    else:fit(int(sys.argv[2]))

