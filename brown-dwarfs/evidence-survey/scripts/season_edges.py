"""Acceptance-ratio checks within the same HD 13724 likelihood.

Use the stored joint coordinates on each endpoint. Full-support insertion
and its exact inverse add or remove just one inner orbit. In particular,
for CD we must compare removing C and D on different edges. The orbits
occupy disjoint period windows and are not exchangeable.
"""
from season137 import *
from scipy.stats import qmc
from scipy.special import expit
from collections import defaultdict
def pathset(plan):
    if plan=='test':return ['n','b']
    if plan=='few':return ['n','c','d','cd']
    if plan=='core':return ['n','b','c','cb','d','db','cd','cdb']
    if plan=='main':return pathset('core')+['y','z']
    if plan=='bins':return ['n','b']+[z+j for z in partition for j in ('','b')]
    return plan.split(',')
def links(types):
    for name in types:
        if name=='n':continue
        for i,k in enumerate(name):
            low=(name[:i]+name[i+1:]) or 'n'
            if low in types:yield low,name,i,k
def compact(name,target,m,X,M,w):
    h=HOSTS[model(name)];n=m.nw
    q=n+7*len(h)
    s=dict()
    def pct(prefix,x):
        for t,v in zip(('05','50','95'),quant(x,w,[.05,.5,.95])):s[prefix+t]=v
    if h.count('A')==2:
        a,b=[orbit_values(X,M,h,n,r) for r in range(2)]
        a0,b0=a['a'],b['a']
        inner=np.minimum(a0,b0);outer=np.maximum(a0,b0)
        e1=np.where(a0<b0,a['e'],b['e']);e2=np.where(a0<b0,b['e'],a['e'])
        r=(inner+outer)*.5*np.cbrt((a['m']+b['m'])/(3.*MJ*M[:,4]))
        gap=outer*(1.-e2)-inner*(1.+e1)
        s['separated']=w@(gap>0.);s['gap3']=w@(gap>3.*r)
        pct('gapHill',gap/r)
    for i,c in enumerate(h):
        o=orbit_values(X,M,h,n,i)
        pct(name[i]+'p',o['p']);pct(name[i]+'K',o['K'])
        if c=='A':
            pct(name[i]+'msini',o['m']*np.sin(o['i']*np.pi/180.))
            pct(name[i]+'amp',o['alpha'])
            # The star-side mass must also map to an allowed B fraction.
            L=np.cbrt((M[:,4]*MJ)**2*M[:,5])
            q0=o['m']/L
            s[name[i]+'match']=w@((q0>=.001)&(q0<=.1))
        else:
            pct('logf',np.log10(o['m']/M[:,5]))
            s['withinHill']=w@(o['apo']<o['limit'])
    return s
def analyze(s,rep,plan,n=8192):
    m=build(make(s,rep%3))
    names=pathset(plan);shape={};draw={};v={};z={};cells=[]
    seed0=seedof(s,rep,plan);rng=np.random.default_rng(seed0)
    for label in names:
        p,c=source(s,label,rep);h=HOSTS[model(label)]
        t=shape[label]=None
        with np.load(p) as f:
            t=shape[label]=Windows(m,h,c['scale'],label,f['chart'])
            w=probability(f['lw']);ix=resamp(w,n,rng)
            x=f['x'];U=draw[label]=f['u'][ix];M=f['meta']
            values,xx=t.batch(U,True)
            np.testing.assert_allclose(xx,x[ix],rtol=1.e-9,atol=1.e-7)
            assert np.isfinite(values).all()
            v[label]=values;z[label]=c['logz']
            cells.append(dict(setting=s,rep=rep,plan=plan,name=label,**compact(label,t,m,x,M,w)))
    out=[]
    for lo,hi,pos,k in links(names):
        x=draw[lo]
        # Each scrambled set supplies two fresh draws per posterior sample.
        N=2*n
        sample=qmc.Sobol(7,scramble=True,seed=int(rng.integers(10**9))).random_base2(int(np.ceil(np.log2(N))))[:N]
        new=insert(np.tile(x,(2,1)),sample,pos,m.nw)
        old=drop(draw[hi],pos,m.nw)
        a=shape[hi].batch(new)-np.tile(v[lo],2)
        b=v[hi]-shape[lo].batch(old)
        assert not np.isnan(a).any() and not np.isnan(b).any()
        val,overlap=ratio(a,b)
        f=expit(a-val);r=expit(val-b)
        assert abs(f.mean()-r.mean())<1.e-6
        group=np.array([ratio(c,d)[0] for c,d in zip(np.array_split(a,8),np.array_split(b,8))])
        q=dict(setting=s,rep=rep,plan=plan,num=hi,den=lo,insert=k,seed=seed0,n=n,lnBC=val,odds=np.exp(val),nested=z[hi]-z[lo],
               discrepancy=z[hi]-z[lo]-val,overlap=overlap,eff1=ess(f),eff2=ess(r),
               sd=group.std(ddof=1)/np.sqrt(8.),max1=f.max()/f.sum(),max2=r.max()/r.sum())
        out.append(q);print(hi,lo,q['odds'],q['overlap'],q['discrepancy'],flush=True)
    tag=sid(s)+'_'+plan.replace(',','-')+'_'+str(rep)
    write('ssedge_'+tag,out);write('sscompact_'+tag,cells)
def seedof(s,r,t):
    return int.from_bytes(__import__('hashlib').sha256(('edge_'+s+str(r)+t).encode()).digest()[:4],'big')
if __name__=='__main__':
    _,it,settings,plan,*n=sys.argv
    a=settings.split(',');rep,ii=divmod(int(it),len(a))
    analyze(a[ii],rep,plan,*map(int,n))
