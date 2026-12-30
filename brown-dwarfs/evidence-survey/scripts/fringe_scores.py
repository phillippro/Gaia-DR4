"""Host comparison and conditional branch probabilities for raw visits.
Keep sky predictions from fits that excluded the new visits. The prediction
date MJD 59804.375 is fixed before measuring the optical fringes on that night.
"""
from fringe import *
from ratio import ratio,insert,drop
from scipy.stats import qmc
def init(key,case,rule):
    d,info=data(key,case);k=specs()[key][0];m=Model(k,data=d)
    assert rule in ('hill','free')
    if rule=='hill':
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(m.ptr,.4)
    return m,info
def table(key,case,rule,j,rep,n=4096):
    m,info=init(key,case,rule);k=m.k;h=HOSTS[j]
    seed=882144+rep*100+j+int(k)
    rng=np.random.default_rng(seed)
    f=directory(key,case,rule)
    path,desc=list(list_results(k,j,[f]))[rep]
    with np.load(path) as g:
        v=probability(g['lw']);xi=resamp(v,n,rng)
        x=g['x'][xi];M=g['meta'][xi]
    w=np.full(n,1./n)
    start=m.nw+7*len(h)
    z=dict(key=key,hd=k,case=case,rule=rule,rep=rep,j=j,seed=desc['seed'],drawseed=seed,
           logz=desc['logz'],error=desc['err'],n=n,ess=ess(v),ncall=desc['ncall'])
    def describe(tag,y,store=z):
        for b,a in zip(('05','16','50','84','95'),np.percentile(y,(5,16,50,84,95))):store[tag+b]=a
    for i,code in enumerate(h):
        vec=orbit_values(x,M,h,m.nw,i)
        for t in ['p','alpha','m','K','e']:describe(code+str(i)+'_'+t,vec[t])
        z[code+str(i)+'_feasible']=np.mean(vec['apo']<=vec['limit'])
    for y,p in [(x[:,start],'G'),(x[:,start+4],'annual'),(M[:,5],'MB'),(M[:,0],'axis'),(M[:,1],'ecc')]:describe(p,y)
    rows=[];pred=[]
    if info:
        crit=np.zeros((n,len(info),20))
        d=[]
        for i,t in enumerate(x):
            y=m.predict(t[:start],h)[0]
            a,p=match(m,y,t[start:])
            d.append(a)
            for l,wts in enumerate(p):crit[i,l,:len(wts)]=wts
        describe('delta',d)
        for l,(u,q) in enumerate(info.items()):
            branch=m.d['fringes'][u]
            for i,r in enumerate(branch):
                p=crit[:,l,i]
                rows.append(dict(key=key,case=case,rule=rule,hd=k,j=j,rep=rep,night=q['night'],
                    rank=q['ranks'][i],east=r[0],north=r[1],sky_weight=r[-1],adopted=p.mean(),
                    draws_se=p.std()/n**.5,kept=q['kept'],loss=q['loss'],proposal=int(i==q['chart'])))
    # The three fixed dates include an unseen night and two withheld controls.
    if k=='4747':
        t=np.array([59802.38654551,59804.375,60146.341])
        Y,A,B=predict(m,x,h,t)
        T=Y[:,:,:2];inc=T-T[:,:1]
        for i,date in enumerate(t):
            xy=T[:,i];mov=inc[:,i]
            item=dict(key=key,case=case,rule=rule,hd=k,j=j,rep=rep,mjd=date,
                      included=int(np.any(m.d['ti'].astype(int)==int(date))),extra=j,
                      mean_e=xy[:,0].mean(),mean_n=xy[:,1].mean(),rho=np.corrcoef(xy.T)[0,1])
            for tag,a in [('E',xy[:,0]),('N',xy[:,1]),('dE',mov[:,0]),('dN',mov[:,1]),
                          ('dR',np.linalg.norm(mov,axis=1)),('Bvel',B[:,i,2]),('Avel',A[:,i,2])]:describe(tag,a,item)
            pred.append(item)
    return z,rows,pred
def direct_edges(key,case,rule,rep,j,n=16384):
    m,info=init(key,case,rule)
    f=directory(key,case,rule);rng=np.random.default_rng(714014+rep*100+j)
    def build(l):
        path,desc=list(list_results(m.k,l,[f]))[rep]
        with np.load(path) as d:
            v=probability(d['lw']);ix=resamp(v,n,rng)
            u=d['u'][ix];p=Posterior(m,HOSTS[l],desc['scale'],chart=d['chart'])
            z,x=p.batch(u,True)
            np.testing.assert_allclose(x,d['x'][ix],atol=2.e-6)
            keep=(d['logwt']-logsumexp(d['logwt']))>-70.
            assert keep.sum()==len(v)
            np.testing.assert_allclose(z,d['logl'][keep][ix],atol=2.e-6,rtol=1.e-10)
        return p,u,z,desc['logz']
    l,u,a,Z=build(j);g,v,b,Y=build(j+2)
    extra=qmc.Sobol(7,scramble=True,seed=rng).random_base2(int(np.log2(n)))
    h=g.batch(insert(u,extra,j,l.n))-a
    d=b-l.batch(drop(v,j,l.n))
    value,over=ratio(h,d)
    chunks=[ratio(s,r)[0] for s,r in zip(np.array_split(h,8),np.array_split(d,8))]
    return dict(key=key,case=case,rule=rule,hd=m.k,rep=rep,j=j,larger=j+2,n=n,
                 nested=Y-Z,bridge=value,overlap=over,split_error=np.std(chunks,ddof=1)/np.sqrt(8.))
def score(key,case,rule,rep):
    t=time.time();zs=[];peaks=[];pred=[];edges=[]
    for j in range(5):
        z,p,d=table(key,case,rule,j,rep)
        zs.append(z);peaks+=p;pred+=d
        z['delta0']=z['logz']-zs[0]['logz']
        print(j,z['logz'],z['delta0'],round(time.time()-t,1),flush=True)
    for j in [0,1]:
        e=direct_edges(key,case,rule,rep,j)
        print(e,flush=True);edges.append(e)
    for rows,n in [(zs,'model'),(peaks,'probs'),(pred,'point'),(edges,'edge')]:
        if rows:write('fringe_'+n+'_'+key+'_'+case+'_'+rule+'_'+str(rep),rows)
if __name__=='__main__':score(*sys.argv[1:4],int(os.environ.get('SLURM_ARRAY_TASK_ID',0)))

