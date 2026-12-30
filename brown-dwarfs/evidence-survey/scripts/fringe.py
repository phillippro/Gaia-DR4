"""Fit full multimodal GRAVITY locations jointly with Gaia/Hipparcos and RV.
An image is entered once. The nominal ellipse supplied for the proposal does
not appear again in the likelihood. Check the C++ sum against direct dense
covariance calculations for every branch, including same-year cross terms.
"""
from draws import *
from omissions import add
from sample import Posterior,run
import time,sys,itertools
lib.select_fringe.argtypes=[ptr,ptr,ptr,ptr];lib.select_fringe.restype=dbl
ROOT=D/'gravity'/'astrometry'
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def ellipse(r,prefix=''):
    a,b,c=map(float,[r[prefix+x] for x in ('eE','eN','rho')])
    assert a>0. and b>0. and abs(c)<1.
    return np.array([[a*a,a*b*c],[a*b*c,b*b]])
def readmodes(night,case='main',cap=10,threshold=1.e-7):
    label=case if case in ('order6','time','pipeline','before','after') else 'standard'
    prior=case if case in ('hot','narrow','wide','quoted') else 'main'
    stat=next(r for r in read(ROOT/('mode_stats_'+night+'_'+label+'.csv')) if r['prior']==prior)
    src=[r for r in read(ROOT/('mixture_'+night+'_'+label+'.csv')) if r['prior']==prior]
    alt=[r for r in read(ROOT/('mixture_'+night+'_standard.csv')) if r['prior']=='main' and r['local_eE']]
    def xy(r):return np.array([r['east'],r['north']],float)
    a=np.array([xy(u) for u in alt])
    table=[];ranks=[]
    for r in src:
        z=float(r['weight']);x=xy(r);u=np.linalg.norm(a-x,axis=1);i=u.argmin()
        if case=='resample':z=float(r['bootstrap'])
        if z<threshold:continue
        C=ellipse(r)
        if case not in ('quoted','formal') and u[i]<.8:
            A=ellipse(alt[i],'local_')
            L=np.linalg.cholesky(A);M=np.linalg.inv(L)
            e,T=np.linalg.eigh(M@C@M.T);t=L@T*np.sqrt(np.maximum(1.,e))
            C=t@t.T
        if case=='floor':C+=np.eye(2)*.20**2
        table.append([*x,C[0,0],C[0,1],C[1,1],z]);ranks.append(int(r['rank']))
    table=np.asarray(table)
    use=np.argsort(-table[:,-1])[:cap]
    table=table[use].copy();ranks=np.array(ranks)[use]
    kept=table[:,-1].sum()
    table[:,-1]/=kept
    return table,float(stat['mjd']),ranks,kept,float(stat['loss'])
def as_cov(r):return np.array([[r[2],r[3]],[r[3],r[4]]])
def specs():
    return {
       'first':('4747',['59802'],[],True),
       'alone':('4747',['59802'],[60146],True),
       'before':('4747',[],[59802,60146],False),
       'two':('4747',['59802','59804'],[60146],True),
       'second':('4747',['59804'],[59802,60146],True),
       'last':('4747',['60146'],[59802],True),
       'original':('4747',['59802','60146'],[],True),
       'full':('4747',['59802','59804','60146'],[],True),
       'independent':('4747',['59802','59804','60146'],[],False),
       'jul':('206893',['60127'],[],True),
       'both':('206893',['60127','60127c'],[],True),
       'noB':('206893',['60127c'],[60127],True),
       'augjul':('206893',['60127','59454c'],[],True),
       'early':('206893',['59454c'],[60127],True)}
def data(key,case='main',extra=False,idxmap=None):
    k,dates,remove,annual=specs()[key];d=config(k)
    for n in remove:
        sel=(np.floor(d['ti'])==n)&(d['cams']=='GRAVITY')&d['bb']
        assert sum(sel)==1
        omit_image(d,d['ti'][sel])
    d['fringes']={};report={}
    for name in dates:
        a,t,ranks,kept,lost=readmodes(name,case)
        assert np.allclose(t//1.,float(name.rstrip('c')))
        sel=(d['cams']=='GRAVITY')&(np.floor(d['ti'])==int(t))&(d['bb']==(not name.endswith('c')))
        # Choose a tangent point close to archival ephemerides solely to
        # reduce variance. Its rank has no privileged weight in the likelihood.
        hint={59804:[-275.,-432.],60146:[-303.,-384.]}.get(int(t),a[0,:2])
        if sum(sel):
            i,=np.flatnonzero(sel);hint=d['xy'][2*i:2*i+2].copy()
        near=int(np.argmin(np.linalg.norm(a[:,:2]-hint,axis=1)))
        if idxmap and name in idxmap:near=int(idxmap[name])
        g=a[near];C=as_cov(g)
        if not sum(sel):
            i=len(d['ti']);add(d,t,g[:2],C,isB=not name.endswith('c'))
        else:
            d['ti'][i]=t
            d['xy'][2*i:2*i+2]=g[:2];d['ci'][2*i:2*i+2,2*i:2*i+2]=C
        assert d['cams'][i]=='GRAVITY'
        d['fringes'][i]=a
        report[i]=dict(night=name,prior=case,kept=kept,loss=lost,ranks=ranks,chart=near)
    if annual:d.update(era=True,free_era=True)
    if extra:
        assert key=='alone'
        i=next(iter(d['fringes']))
        a=d['fringes'][i].copy()
        a[:,0]-=.23;a[:,1]+=.35
        add(d,d['ti'][i]+2.,a[0,:2],as_cov(a[0]))
        d['fringes'][len(d['ti'])-1]=a
    return d,report
def match(m,z,s):
    y=np.empty((len(m.d['fringes']),20))
    g=lib.select_fringe(m.ptr,addr(z),addr(s),addr(y))
    w=[]
    for p,q in zip(y,m.d['fringes'].values()):
        v=p[:len(q)]
        assert min(v)>-1.e-10 and abs(v.sum()-1.)<1.e-7
        w.append(v)
    return g,w
def direct(m,z,s):
    k=m.ni*2
    C=m.covariance(s)[:k,:k]
    d=z[:k]-m.y[:k]
    def ll(C,r):
        H=np.linalg.cholesky(C)
        e=np.linalg.solve(H,r)
        return -.5*(e@e)-np.log(np.diag(H)).sum()
    ref=ll(C,d);log=[];branch=m.d['fringes']
    idx=list(itertools.product(*(range(len(q)) for q in branch.values())))
    for which in idx:
        y=d.copy();S=C.copy();prior=0.
        for a,(j,r) in zip(which,branch.items()):
            u=slice(2*j,2*j+2);y[u]=z[u]-r[a,:2]
            S[u,u]+=as_cov(r[a])-m.d['ci'][u,u];prior+=np.log(r[a,-1])
        log.append(ll(S,y)+prior)
    delta=logsumexp(log)-ref
    return delta,[np.bincount(u,weights=probability(log)) for u in np.array(idx).T]
def checks(key,extra=False):
    k=specs()[key][0];d,rep=data(key,extra=extra)
    m=Model(k,data=d);x=m.w0
    p=Posterior(m,'B');jac=p.verify()
    rng=np.random.default_rng(22341);rows=[]
    for n in range(15):
        s=m.standard.copy()
        s[0]=np.exp(rng.uniform(np.log(.005),np.log(2.7)))
        s[4]=np.exp(rng.uniform(np.log(.003),np.log(.48)))
        z=m.predict(x)[0]
        for i,v in d['fringes'].items():z[2*i:2*i+2]=v[n%len(v),:2]+rng.normal(0.,.1,2)
        f,par=match(m,z,s);g,alt=direct(m,z,s)
        err=max([np.max(abs(u-v)) for u,v in zip(par,alt)]+[0.])
        np.testing.assert_allclose(f,g,atol=2.e-6,rtol=1.e-10);assert err<1.e-6,err
        rows.append(dict(key=key,fixture=int(extra),n=n,jac=jac,noise=s[0],year=s[4],delta=f,reference=g,err=f-g,allocation_err=err))
    write('fringe_check_'+key+('_test' if extra else ''),rows)
    print(key,rep,'max',max(abs(r['err']) for r in rows),max(r['allocation_err'] for r in rows),jac,flush=True)
def directory(key,case,rule,suffix=''):
    return 'fringe_%s_%s_%s%s'%(key,case,rule,suffix)
def fit(key,case,rule,i,live=640,suffix=''):
    k=specs()[key][0];d,r=data(key,case)
    print(key,case,rule,r,flush=True)
    assert all(v['kept']>.99 and v['loss']<.005 for v in r.values()) or case!='main'
    rep,j=divmod(i,5)
    seed=754014+1000*list(specs()).index(key)+100*['main','quoted','floor','resample','hot','pipeline','order6','narrow','wide'].index(case)+30*int(rule=='hill')+i
    run(k,j,seed,live+rep*75,['rwalk','rslice','rwalk'][rep],[1.,.94,1.02][rep],'base',None,
        directory(key,case,rule,suffix),.055,68+rep*6,d,hill=.4 if rule=='hill' and j else 0.)
if __name__=='__main__':
    if sys.argv[1]=='check':
        for key in sys.argv[2:]:checks('alone',True) if key=='fixture' else checks(key)
    else:fit(*sys.argv[1:4],*map(int,sys.argv[4:]))

