"""J2325, combine individual RVS spectra with the full astrometric fits.

For each independent path replicate, pool its three period strata
including their prior probability. Resample the two sides separately.
Use a defensive mixture of the alternatives on B, then integrate line
fractions, orbital reflections and systemic velocity for each draw.
Never fit the published mean spectrum, epoch velocities, or a summary
of the same Gaia data as extra observations.
"""
from blend_model import (P,F,grid,Library,Engine,Geometry,SimpleNamespace,
    logsumexp,np,rd,save,margin,os,sys,zlib,monotonic,predict,velocity,zproj,ellipse)
from itertools import product
WIN=P/'windows'
def norm(x,axis=None):
    return np.exp(x-logsumexp(x,axis=axis,keepdims=True))
def tags(form,method):
    if method=='long':return 'pathSignal' if form in ('commonangles','commonanglesordered')else 'pathProfiles'
    if form=='commonangles':return 'pathFluxFree'
    if form=='commonanglesordered':return 'pathFluxOrdered'
    return 'pathColors'
def sample(form,mirror,method,rep,side,N,seed):
    root=WIN/tags(form,method);rng=np.random.default_rng(seed)
    models=(['A'] if mirror else ['A','both'])if side else ['null','B']
    fields=['h','F','sa','pA','planet','parent','mass','Po']
    info={k:[]for k in [*fields,'cal','band','index']}
    logs=[];tests=[]
    for j,band in enumerate(['short','long','other']):
        stem=f'{form}_{band}_{mirror}_{rep}'
        d=rd(root/('end_'+stem+'.csv'))
        truth={t['model']:float(t['ln'])for t in d if t['method']==method}
        with np.load(root/f'state_{stem}_{side}.npz') as p:
            cal=p['cal'];n,m=cal.shape[:2]
            v=np.stack([p[x+'_'+method] for x in models]).reshape(len(models),-1)+p['ln']-np.log(n*m)
            for k,x in enumerate(models):tests.append(abs(logsumexp(v[k])-truth[x]))
            logs.append(v)
            for k in fields:info[k].append(np.tile(p[k],(n,1)if k in ('h','sa')else n))
            info['cal'].append(cal.reshape(n*m,-1))
            info['band'].append(np.full(n*m,j))
            info['index'].append(np.tile(np.arange(m)+m*j,n))
    test=max(tests)
    assert test<2.e-7,test
    z=np.concatenate(logs,axis=1)
    L=logsumexp(z,axis=1)
    prob=np.exp(z-L[:,None]);q=prob.mean(0)
    # A randomized, systematic selection. Keep identical states across
    # all sign checks, velocity resolutions, masks and templates.
    order=rng.permutation(len(q))
    indices=order[np.searchsorted(np.cumsum(q[order]),(np.arange(N)+rng.random())/N)]
    d={k:np.concatenate(v)[indices]for k,v in info.items()}
    w=prob[:,indices]/(q[indices]*N)
    assert np.max(w*N)<=2.+1.e-8 and np.min(w.sum(1))>0.
    d['logw']=np.log(np.maximum(w,1.e-300))
    d['L']=L;d['models']=models;d['test']=test;d['handle']=tags(form,method)
    return SimpleNamespace(**d)
def check_velocity(h,pa,t):
    k=min(12,len(h));g=h[:k];u=t[::8]
    eps=1.e-7
    def radial(t0):return np.einsum('ijk,ik->ij',ellipse(t0,g[:,0],g[:,1],g[:,2]),zproj(g))
    num=(radial(u+eps)-radial(u-eps))*(4.74047/(2*eps*pa[:k,None]))
    vel=velocity(g,pa[:k],u);err=np.max(abs(num-vel)/(1.+abs(vel)))
    assert err<3.e-5,err
    return err
def geometry(lib,d,side):
    p=d.cal[:,4]
    g=Geometry(lib).setup(SimpleNamespace(L=0.),dict(h=d.h,frac=d.F),d.cal,p)
    test=g.check(d.cal,d.h)
    test=max(test,check_velocity(d.h,p,g.t))
    if side:
        g.y,g.z=g.sky(d.sa,p)
        g.z*=g.branch(d.sa,p)[:,None]
        test=max(test,check_velocity(d.sa,p,g.t))
    else:g.y=g.z=np.zeros_like(g.s)
    assert np.max(abs(g.a2+g.y-g.a1-g.s-g.y))<1.e-7
    return g,test
SCENARIOS={
    'plus':(.146,1.,0.),'minus':(-.146,1.,0.),'noAL':(0.,1.,0.),
    'weak':(.12,1.,0.),'strong':(.17,1.,0.),'onlyAL':(.146,0.,0.),
    'corr':(.146,1.,1.),'uncorr':(.146,1.,-1.),'static':(0.,0.,0.)}
def predictions(g,scenario,side):
    al,rv,c=SCENARIOS[scenario]
    # g.a2 contains the position of the centre of mass of A2 and
    # its putative planet. Only stellar lines carry the fast orbit.
    for i in ((-1,1)if rv else (0,)):
        u=al*g.a1-i*g.f*g.rv+c*g.corr
        v=al*g.a2+i*(1.-g.f)*g.rv+c*g.corr
        for k in ((-1,1)if rv and side else (0,)):
            yield i,k,u,v+al*g.y+k*g.z
def arms(eng,g,scenario,side,fs,scatter):
    T=[];edge=[];maxu=maxv=0.
    for i,k,x,y in predictions(g,scenario,side):
        maxu=max(maxu,np.max(abs(x)));maxv=max(maxv,np.max(abs(y)))
        L=[];R=[]
        for f in fs:
            a=eng.scores(x,y,f,scatter)['mean']
            L.append(logsumexp(a,axis=1)-np.log(len(eng.grid)))
            R.append(norm(a,1)@(abs(eng.grid)>max(eng.grid)-8.))
        T.append(np.array(L));edge.append(np.array(R))
    v=np.array(T);f=np.array(edge)
    score=logsumexp(v,axis=(0,1))-np.log(v.shape[0]*v.shape[1])
    p=norm(v,(0,1))
    return score,(p*f).sum((0,1)),maxu,maxv,p.sum(0),p.sum(1)
def one(eng,lab,scenarios,scatter,N,seed,side):
    d=sample(lab['form'],lab['mirror'],lab['method'],lab['rep'],side,N,seed)
    g,err=geometry(eng.lib,d,side)
    z=[]
    for scenario in scenarios:
        start=monotonic()
        score,edge,mu,mv,f,t=arms(eng,g,scenario,side,[.2,.3,.4],scatter)
        for j,model in enumerate(d.models):
            w=d.logw[j];extra=logsumexp(w)
            # The baseline conditional integral is known analytically
            # in these resampled draws. Use its exact value for zero signal.
            v=logsumexp(w+score)-extra
            p=norm(w+score)
            q=np.bincount(d.index,weights=p)
            tid=np.unique(np.c_[d.band,d.parent],axis=0,return_inverse=True)[1].reshape(-1)
            b=np.bincount(tid,weights=p)
            r=dict(**lab,path=d.handle,seed=seed,side=side,model=model,scenario=scenario,
                   predicted=err,check=d.test,norm=extra,original=d.L[j],rvs=v,joint=v+d.L[j],
                   peak=max(q),ess=1./(q@q),ancestor=1./(b@b),peak_parent=max(b),
                   edge=p@edge,span1=mu,span2=mv,fast=np.max(abs(g.z)),
                   order=p@(d.F<=.5),F=p@d.F,total=p@d.mass,period=p@d.Po,
                   short=p@(d.band==0),long=p@(d.band==1),cap=p@(d.planet>=12.),
                   f20=f[0]@p,f30=f[1]@p,f40=f[2]@p,node=t[:max(1,len(t)//2)].sum(0)@p,
                   inner=t[::2].sum(0)@p if len(t)==4 else 1.,time=monotonic()-start)
            print(model,scenario,*[round(r[k],5)for k in ('rvs','norm','ess','edge','span1','span2','fast','time')],flush=True)
            z.append(r)
    return z
def main():
    tag,forms,methods,mirrors,pairs,mask,vis,scat,parameters,N,step,scen=sys.argv[1:13]
    dims=list(product(*(q.split(',')for q in (forms,methods,mirrors,pairs,mask,vis,scat,parameters))))
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(dims))
    form,method,m,j,ma,vs,sc,pr=dims[i]
    assert rep<4
    seed=zlib.crc32(f'arms03_{form}_{method}_{m}_{rep}_{N}'.encode())
    pair=grid('w30')[int(j)]
    a=Library('w30',pair,ma,pr,vs,step=min(1.,float(step)),extent=208.)
    E=Engine(a,step=float(step));test=E.validate();a.test(N=24)
    lab=dict(tag=tag,form=form,method=method,mirror=int(m),rep=rep,num=j,pair=pair,
        mask=ma,vis=vs,weight=pr,scatter=sc,N=int(N),nvis=a.n,step=step,engine=test)
    print(lab,flush=True)
    values=[]
    for side in [0,1]:values+=one(E,lab,scen.split(','),float(sc),int(N),seed+side,side)
    dst=F/tag;dst.mkdir(exist_ok=True)
    save(dst/f'arm_{rep}_{i}.csv',values)
if __name__=='__main__':main()
