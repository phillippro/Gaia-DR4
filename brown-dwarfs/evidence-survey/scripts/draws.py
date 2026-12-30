"""Nested posterior accounting. All likelihoods retain the constant of the same system."""
from forward import *
from scipy.special import logsumexp
import csv,json
O=D/'outputs';R=D/'tables'
def write(fn,rows):
    if not rows:raise ValueError(fn)
    R.mkdir(exist_ok=True,parents=True)
    cols=list(dict.fromkeys(c for r in rows for c in r))
    with open(R/(fn+'.csv'),'w') as f:
        w=csv.DictWriter(f,cols);w.writeheader();w.writerows(rows)
def read(fn):
    with open(R/(fn+'.csv')) as f:return list(csv.DictReader(f))
def list_results(k,j,folders=('main','slice')):
    for folder in folders:
        for a in sorted((O/folder).glob(f'{k}_M{j}_*.json')):
            d=json.loads(a.read_text())
            yield a.with_suffix('.npz'),dict(folder=folder,**d)
def quant(x,w,q=(.025,.16,.5,.84,.975)):
    ix=np.argsort(x);a=w[ix]
    u=(np.cumsum(a)-a*.5)/np.sum(a)
    return np.interp(q,u,x[ix])
def probability(lw):
    return np.exp(lw-logsumexp(lw))
def ess(w):return w.sum()**2/(w@w)
def load(k,j,folders=('main','slice'),minruns=1):
    paths=list(list_results(k,j,folders))
    if len(paths)<minruns:raise ValueError((k,j,folders,len(paths)))
    X=[];M=[];W=[];Z=[];si=[]
    for path,d in paths:
        with np.load(path,allow_pickle=False) as u:
            ok=u['lw']>-40.
            M.append(u['meta'][ok]);X.append(u['x'][ok])
            w=u['lw'][ok];W.append(w-logsumexp(w))
            Z.append(d['logz']);si.append(d['err'])
    z=logsumexp(Z)-np.log(len(Z))
    w=probability(np.concatenate([v+z0 for v,z0 in zip(W,Z)]))
    return np.concatenate(X),np.concatenate(M),w,z,np.array(Z),np.array(si)
def resamp(w,n,rng):
    # Randomized systematic resampling, with a shuffle to avoid order effects.
    I=np.searchsorted(np.cumsum(w/w.sum()),(np.arange(n)+rng.uniform())/n)
    rng.shuffle(I);return I
def orbit_values(X,M,h,n,j):
    t=h[j];r=8+3*j;u=n+7*j
    if j<2:p,mass,axis=M[:,r:r+3].T
    else:
        assert j==2 and h=='AAB'
        p=np.exp(X[:,u]);mass=M[:,5]*np.exp(X[:,u+1])
        axis=M[:,7]*np.exp(X[:,u+1])*np.cbrt(M[:,5]/MJ*(p/YR)**2)
    e,cosi=X[:,u+2:u+4].T
    ma,mb,mc,plx=M[:,4:8].T
    total=ma if t=='A' else mb/MJ
    a=np.cbrt(total*(p/YR)**2)
    K=2*np.pi*axis*AU/(p*86400*plx)*np.sqrt((1.-cosi**2)/(1.-e*e))
    rho=M[:,0]*(1.-M[:,1])
    if t=='A':
        closest=np.where(mc>0,M[:,2]*(1.-M[:,3]),rho)
        limit=.30*closest
    else:
        limit=.4*rho*np.cbrt((mb/MJ)/(3.*(ma+mc/MJ)))
    pmax=YR*np.sqrt((limit/(1.+e))**3/total)
    return dict(p=p,m=mass,alpha=1000*axis,e=e,i=np.degrees(np.arccos(cosi)),K=K,a=a,apo=a*(1.+e),limit=limit,
        q=mass/(total*MJ-mass),pmax=pmax)
def reweights(k,j,X,M,w):
    h=HOSTS[j];n=16 if k=='206893' else 9
    null=np.ones(len(X));cold=null.copy();dyn=null.copy();flat=null.copy();low=null.copy();massratio=null.copy()
    data={}
    for a,t in enumerate(h):
        u=orbit_values(X,M,h,n,a);data[a]=u
        p=u['p'];e=u['e']
        low*=3.*.8*(1.-e)**2/(1.-.2**3)
        # Change the extra mass prior to uniform, retaining the same endpoints.
        lo,hi=(.03,13.) if t=='A' else (.001,.1)
        m=u['m'] if t=='A' else u['m']/M[:,5]
        flat*=m*np.log(hi/lo)/(hi-lo)
        Pcut=np.clip(u['pmax'],10.,1000.)
        # For very small pericentres there is no admissible extra orbit in this search.
        # Their probability contributes zero without redefining the common wide prior.
        dyn*=np.where((Pcut>10.)&(p<=Pcut),np.log(100.)/np.maximum(1.e-12,np.log(Pcut/10.)),0.)
        if t=='B':
            massratio*=(u['q']<=.10)*np.log(100.)/np.log((1/11.)/.001)
    # The reference outer eccentricity density is 2e/0.98^2. Uniform is an alternative.
    uniform_e=.49/M[:,1]
    if k=='206893':uniform_e*=.49/M[:,3]
    for name,r in [('base',null),('inner_beta13',low),('uniform_mass',flat),('apocentre_window',dyn),('B_ratio_0p10',massratio),
                   ('outer_uniform_e',uniform_e)]:
        z=w@r
        yield name,np.log(z) if z>0 else -np.inf,ess(w*r) if z>0 else 0.
def metrics(k,j,folders,minruns=1):
    X,M,w,z,Z,E=load(k,j,folders,minruns)
    m=Model(k);n=m.nw;h=HOSTS[j]
    assert M.shape[1]==23 and np.all(M[:,0]>0)
    check(m,X[resamp(w,8,np.random.default_rng(5))],h)
    base=dict(hd=k,model=j,host=h or 'none')
    summary=dict(base,logz=z,err=np.sqrt(np.mean(E**2)/len(Z)),spread=np.ptp(Z),runs=len(Z),ess=ess(w))
    by=[]
    for i,t in enumerate(h):
        o=orbit_values(X,M,h,n,i)
        sub=dict(base,component=i+1,side=t)
        for a in ('p','m','e','alpha','K','i','q'):
            for u,v in zip(['025','16','50','84','975'],quant(o[a],w)):sub[a+u]=v
        sub['near277_5pct']=w@(abs(o['p']/277.59-1.)<.05)
        sub['inside_apocentre']=w@(o['apo']<=o['limit'])
        sub['q_le_0p1']=w@(o['q']<=.10)
        by.append(sub)
    rows=[]
    for key,v in [('a_au',M[:,0]),('ecc',M[:,1]),('ma',M[:,4]),('mb',M[:,5]),('mc',M[:,6]),('plx',M[:,7]),
        ('chi_img',M[:,14]),('chi_scan',M[:,15]),('chi_rv',M[:,16])]+list(zip(['gravity_mas','other_mas','gaia_group_mas','red_frac',
        'cal_gravity','cal_other']+[str(t)+'_jitter' for t in m.d['ins']],X[:,n+7*len(h):].T)):
        q=quant(v,w);rows.append(dict(base,key=key,q025=q[0],q16=q[1],median=q[2],q84=q[3],q975=q[4]))
    return summary,by,rows
def summarize(folders=('main','slice'),out='science',minruns=2):
    summaries=[];components=[];nuisance=[];rw=[];dens=[];logs=[]
    for k in IDS:
        for j,h in enumerate(HOSTS):
            paths=list(list_results(k,j,folders))
            if not paths:continue
            print('reading',k,j,flush=True)
            logs.extend(d for path,d in paths)
            s,o,r=metrics(k,j,folders,minruns)
            summaries.append(s);components+=o;nuisance+=r
            X,M,w,z,Z,E=load(k,j,folders,minruns)
            if folders==('main','slice') or folders==('main','slice','third'):
                for name,a,ne in reweights(k,j,X,M,w):
                    rw.append(dict(hd=k,model=j,prior=name,logz=z+a,delta=a,ess=ne))
                for i,t in enumerate(h):
                    p,mass,axis=M[:,8+3*i:11+3*i].T
                    if t=='B':
                        bins=np.geomspace(10.,1000.,81)
                        for lo,hi in zip(bins,bins[1:]):
                            hit=(p>=lo)&(p<hi)
                            dens.append(dict(hd=k,model=j,lo=lo,hi=hi,prob=w@hit,ratio=(w@hit)*80,
                                m50=quant(mass[hit],w[hit],.5) if hit.any() else np.nan))
    for tab,rows in [('logz',summaries),('extra',components),('parameters',nuisance),('priors',rw),('periods',dens),('runs',logs)]:
        if rows:write(out+'_'+tab,rows)
if __name__=='__main__':summarize()

