"""Short orbits around the star, Ba or Bb with a luminous long B binary.

Draw the two luminous masses and colours from the full physical fit.
An additional dark perturber contributes to the mass of its inner subsystem
and changes the *long* orbit too. Reintegrate all common sky terms. Keep
both line-of-sight nodes of the wide binary separate for prediction.
"""
from photo import *
from kmatch import raw_rvs,single
from klike import Spectra,orbit_rv,check_rv
from scipy.stats import qmc
from scipy.special import logsumexp
from itertools import product
OUTV=HERE/'light_velocity'
RAWV=FULL.parent/'light_velocity'
BRANCHES={'zero':(False,0,''),'star':(True,0,''),'sub':(False,1,'sub'),'planet':(False,1,'planet'),
  'faint':(False,2,'planet'),'both':(True,1,'planet'),'double':(False,1,'double'),
  'fraction':(False,1,'ratio'),'massive':(False,1,'massive'),'bothwide':(True,1,'ratio'),'allmass':(False,1,'allmass')}
def draw(U,mp,recipe):
    # Same mass law on the star and Ba in the relevant paired tests.
    n=len(U)
    if recipe=='ratio':
        m=.001*mp*(100.**U[:,0])
    else:
        a,b={'sub':(.07,1.),'planet':(1.,13.),'massive':(13.,35.),'double':(1.,13.),'allmass':(.07,13.)}[recipe]
        m=a*(b/a)**U[:,0]
    P=.5*80.**U[:,1]
    rel=( (mp+m)/J*(P/Y)**2 )**(1./3.)
    emax=np.minimum(.7,1.-3.*RJ/rel)
    assert min(emax)>.0
    v=np.c_[P,U[:,2]*emax,U[:,3]-.5,rel*m/(mp+m),2.*U[:,4]-1.,T*U[:,5:7]]
    return v,m,rel
def history(obj,z,data,rad=False):
    weight=data['w']
    # Mixture of the physical posterior and the underlying orientation
    # proposal. Some low-mass light draws are strongly upweighted if a dark
    # third object increases the mass of Bb. Preserve support for those.
    mixture=.62*weight+.38/len(weight) if rad else weight
    w=mixture.cumsum();w/=w[-1]
    ix=np.searchsorted(w,z[:,0])
    with np.errstate(divide='ignore'):
        pen=np.log(weight[ix]/mixture[ix])
    U=data['U'][ix];L=data['LL'][ix]
    # Obtain the input coeval masses before adding any new body.
    a=obj.scene
    m=40.+(a.top-40.)*U[:,9]
    b=8.+(m-8.)*U[:,10] if not a.logq else 8.*(m/8.)**U[:,10]
    return ix,U,L,m,b,pen
def generate(obj,z,st,bhost,recipe,m,b):
    h=obj.h
    a=dict(m1=m,m2=b)
    n=len(z)
    if st:
        v,mass,rel=system(z[:,1:8],n,'star',0,h.meta[2]*J)
        a.update(A=v,massA=mass,relA=rel)
    if bhost:
        mp=m if bhost==1 else b
        v,mass,rel=draw(z[:,8:15],mp,recipe)
        a.update(B=v,massB=mass,relB=rel)
    return a
def project(obj,U,LL,a,st,bhost):
    h=obj.h
    n=len(U);nu=np.zeros(n)
    err=max(abs(obj.eval(x)-y)for x,y in zip(U[:10],LL[:10]))if LL is not None else 0.
    assert err<1.e-7
    h.model=int(st)+2*int(bool(bhost));obj.fainter=bhost==2
    x=np.empty((n,7));q=np.empty((n,6));d=np.empty(n);pi=np.empty(n)
    qr=[]
    for i,row in enumerate(U):
        if st:h.u[14:21]=a['A'][i]
        if bhost:
            h.u[21:28]=a['B'][i];obj.planet_mass=a['massB'][i]
        d[i]=obj.eval(row)
        d[i]-=LL[i] if LL is not None else obj.light
        x[i]=obj.th;q[i,:5]=obj.beta;q[i,5]=obj.frac;pi[i]=h.o[16]
        if i<4:qr.append(obj.inspect(row))
    assert np.all(np.isfinite(d)) and min(pi)>0.
    if not h.model and LL is not None:assert max(abs(d))<1.e-6
    frac=(a['m2']+(a['massB']if bhost==2 else 0.))/(a['m1']+a['m2']+a.get('massB',nu))
    assert np.allclose(frac,q[:,5],rtol=1.e-10,atol=1.e-10)
    return dict(ln=d,L=x,pi=pi,bG=q[:,0],bK=q[:,1],fraction=frac),dict(replay=err,qr=max(qr))
def fast(t,dt,p):
    return np.vstack([orbit_rv(t,dt,p[i:i+2048])for i in range(0,len(p),2048)])
def predict(f,a,d,st,bhost):
    n=len(d['pi']);s=f.na
    B=slice(s,None);A=slice(0,s)
    v=np.zeros((n,len(f.time)))
    err=[]
    def evalvec(x,name):
        y=d[name] if name=='L'else a[name]
        err.append(check_rv(f.time[x][::10],f.dt[x][::10],y[:5]))
        return fast(f.time[x],f.dt[x],y)
    o=np.zeros_like(v);o[:,B]=evalvec(B,'L')
    if st:v[:,A]=evalvec(A,'A')
    if bhost:v[:,B]=evalvec(B,'B')
    return v,o,max(err)
def hot(v,b,f,bhost):
    return v*np.where(f.k,b if bhost==2 else 1.-b,1.)
def mean_log(x,y):return np.logaddexp(x,y)-math.log(2.)
def observables(f,bhost,d,v,o,st):
    frac=d['fraction'][:,None];beta=d['bK'][:,None]
    a=hot(v,beta,f,bhost);b=o*(frac-beta)
    def variants(beta):
        t=hot(v,beta,f,bhost);l=o*(frac-beta)
        return integrate(f,t,l,1.5)
    # Alternate orders, weights and variance are not independent evidence.
    # Let the line weight depart from the continuum in each setup.
    shift=f.density(a+b,1.5),f.density(a-b,1.5)
    L0=mean_log(*shift)
    likelihood=dict(base=L0,tighter=integrate(f,a,b,.75),looser=integrate(f,a,b,2.5),
        broad=integrate(f,a,b,3.5),shift=integrate(f,a,b,1.5,drift=5.),
        shape=integrate(f,a,b,1.5,drift=2.),share=integrate(f,a,b,1.5,common=1.),
        dominant=variants(0.),enhance=variants(2.*beta/(1.+beta)),tie=integrate(f,a,b,1.5,tie=2.))
    on=np.array((.35,1.,2.85));var=[]
    for r,t in product(on,on):
        h=r+(t-r)*f.m[None,:]
        var.append(variants(h*beta/(1.+(h-1.)*beta)))
    likelihood['vary']=logsumexp(var,axis=0)-math.log(len(var))
    da,db=f.moments(a)
    q=dict(deltaA=da,deltaB=db,deltaLong=f.moments(b)[1],relShift=f.moments(o)[1],nodeLog=shift[0]-shift[1])
    # Marginal Keck likelihoods computed separately for attribution only.
    x,y=single(f.A,.4),single(f.B,1.5)
    likelihood['keckA']=x(a[:,:f.na]);likelihood['keckB']=mean_log(y((a+b)[:,f.na:]),y((a-b)[:,f.na:]))
    return likelihood,q
def geometry(f,a,d,st,bhost):
    qu={}
    n=len(d['pi']);guard=np.full(n,1.e6)
    for j,k in enumerate('AB'):
        if k not in a:continue
        v=a[k]
        amp=T*KV*v[:,3]*np.sqrt(1.-v[:,4]**2)/(v[:,0]*np.sqrt(1.-v[:,1]**2)*(1.-L_B))
        qu[k+'K']=amp;qu[k+'alpha']=v[:,3]*d['pi'];qu[k+'mass']=a['mass'+k]
        qu[k+'P']=v[:,0];qu[k+'e']=v[:,1]
        if k=='B':
            g=d['bG'] if bhost==2 else 1.-d['bG']
            t=d['bK'] if bhost==2 else 1.-d['bK']
            qu['Balpha']*=g;qu['BK']*=t
            guard=d['L'][:,3]*(1.-d['L'][:,1])/(a['relB']*(1.+v[:,1]))
            qu['q']=a['massB']/a['m'+str(bhost)]
    return guard,qu
def save(tag,k,source,b,rep,N,op='main',noise='std',r0=0):
    start=time.time()
    path=f'{tag}_{source}_{b}_{rep}_{op}_{noise}'
    seed=nam('Vlight_'+path);origin=rep%r0 if r0>0 else -r0
    n=1<<N;st,bhost,recipe=BRANCHES[b]
    obj=Photo(k,source)
    z=qmc.Sobol(15,scramble=True,seed=seed).random_base2(N)
    rad=tag.startswith('vR') and not tag.startswith('vRed')
    where=FULL.parent/'radial' if rad else FULL
    with np.load(where/(filename(k,source,origin)+'.npz'))as data:ix,U,L,m1,m2,pen=history(obj,z,data,rad)
    params=generate(obj,z,st,bhost,recipe,m1,m2)
    d,checks=project(obj,U,L,params,st,bhost)
    d['ln']+=pen
    checks['radial']=int(rad)
    f=Spectra(op,noise)
    v,o,checks['velocity']=predict(f,params,d,st,bhost)
    lk,obs=observables(f,bhost,d,v,o,st)
    guard,details=geometry(f,params,d,st,bhost)
    raw=np.zeros(n)
    if st:
        raw=raw_rvs(params['A'])
        checks['rvs']=max(abs(raw[:32]-raw_rvs(params['A'][:32],step=.5)))
        assert checks['rvs']<.001
    else:checks['rvs']=0.
    d.update(origin_ix=ix,guard=guard,raw=raw,m1=m1,m2=m2,
        longP=d['L'][:,0],longE=d['L'][:,1],**details,**obs)
    for k1 in ('A','B'):
        if k1 in params:d[k1]=params[k1]
    weights={'all':np.ones(n,bool),'5':guard>=5.,'8':guard>=8.}
    out=[]
    for cut,mask in weights.items():
        for test,g in [('sky',np.zeros(n)),('rvs',raw),('keck',lk['base'])]+list(lk.items()):
            if cut!='5'and test not in ('sky','base','looser','shift'):continue
            add=raw if test not in ('sky','rvs','keck','keckA','keckB')else 0.
            q=np.where(mask,d['ln']+g+add,-np.inf)
            h=logsumexp(q);w=np.exp(q-h)
            # A second ESS counts each repeated outer-orbit draw only once.
            agg=np.bincount(ix,weights=w)
            row=dict(tag=tag,key=k,source=source,branch=b,bhost=bhost,n=n,rep=rep,origin=origin,seed=seed,recipe=op,noise=noise,
             cut=cut,test=test,rate=mask.mean(),logint=h-np.log(n),ess=1./(w@w),peak=w.max(),essouter=1./(agg@agg),highouter=agg.max(),
             half=abs(logsumexp(q[:n//2])-logsumexp(q[n//2:])),**checks)
            if cut=='5' and test in ('sky','base','shift','looser','tighter'):
                for name in ('m1','m2','longP','longE','fraction','bG','bK','q','Bmass','BP','Be','Balpha','BK','Amass','AP','AK','deltaA','deltaB','deltaLong','guard'):
                    if name in d:qstats(row,name,w,d[name])
            out.append(row)
    OUTV.mkdir(exist_ok=True);RAWV.mkdir(exist_ok=True)
    write(OUTV/(path+'.csv'),out)
    np.savez(RAWV/(path+'.npz'),**d,**{'l'+k:v for k,v in lk.items()})
    z=next(r for r in out if r['cut']=='5'and r['test']=='base')
    print(path,origin,checks,'s',time.time()-start,'logI',z['logint'],'effective',z['ess'],z['peak'],z['essouter'],flush=True)
def main():
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));tag,N,sources,branches,ops,noises,mod,first=sys.argv[1:9]
    z=list(product(sources.split(','),branches.split(','),ops.split(','),noises.split(',')))
    r,j=divmod(i,len(z));src,b,op,noise=z[j]
    save(tag,'w12',src,b,int(first)+r,int(N),op,noise,int(mod))
if __name__=='__main__':main()
