"""USco 1610 A/B. Conditional evidence and future-epoch validation."""
from us_data import *
TEST=US/'gaia'
def pools(tag,rep,size,opt='main',source='deep',image='main',dim=18):
    prior='flat'if image=='flat'else 'mass'
    if prior=='flat':image='main'
    seed=zlib.crc32(f'us_{tag}_{source}_{image}_{opt}_{rep}'.encode())
    z=qmc.Sobol(dim,seed=seed).random_base2(size)
    with np.load(PATH/f'{source}_{image}_{rep}_{prior}.npz')as h:
        n=len(h['p']);p=h['p'];m=h['m']
        # The source is an independent scramble in each replicate,
        # randomly permuted after stratified resampling.
        j=(z[:,0]*n).astype(int)
        return z,p[j],m[j],h['origin'][j],seed
def logints(model,s,metric,phi,theta,epoch,cut=1024,doValidate=True):
    z,p,m,ix,seed=theta;f=invmass(z[:,1]);beta=light_fraction(z,model)
    sig=27.+53.*z[:,3]
    n=len(p);ng=len(metric)
    g=np.zeros((n,ng));j=np.zeros(len(metric[0].j));ps=[]
    for i in range(0,n,cut):
        h=slice(i,i+cut)
        X=phi[h]
        y=scene(s,X,f[h],beta[h],sig[h],model)
        for e,r in enumerate(metric):
            v=r.full(y);g[h,e]=logsumexp(v,axis=1)
            if e==0:ps.append(logsumexp(v,axis=0))
    q=logsumexp(np.array(ps),axis=0);j=np.exp(q-logsumexp(q))
    w=np.exp(g[:,0]-logsumexp(g[:,0]))
    check=metric[0].validate(y)if doValidate else 0.
    info=dict(code=model,ess=1./(w@w),maxWeight=max(w),distinct=len(np.unique(ix)),check=check,
             logz=logsumexp(g[:,0])-np.log(n),jitter=j@metric[0].j)
    prof=dict(mass=m,f=f,massAb=f*m*J,beta=beta,width=sig,pmag=-2.5*np.log10(beta/(1.-beta)),
              period=p[:,0],ecc=p[:,1],sep=np.linalg.norm(epoch,axis=1))
    for k,x in prof.items():qstats(info,k,x,w)
    for k in range(5):
        info['fold'+str(k)]=info['logz']-logsumexp(g[:,k+1])+np.log(n)if ng>1 else ''
    return info,g[:,0]
def evaluate(tag,source,image,opt,pow2,rep,models,cv):
    TEST.mkdir(parents=True,exist_ok=True)
    s=Data(opt,image)
    th=pools(tag,rep,pow2,opt,source,image)
    z,p,m,j,seed=th
    x0=predict(p,np.array([0.]))[:,0]
    eta=np.concatenate([project(predict(p[i:i+1024],s.t),s.U)for i in range(0,len(p),1024)])
    results=[];post={}
    for code in models:
        groups=[None]+(list(range(5))if cv=='cv'else [])
        metric=[Metric(s,code,q,n=52 if cv=='precise'else 28)for q in groups]
        use=eta
        if code=='freeze':use=x0@s.U.T
        a,g=logints(code,s,metric,use,th,x0)
        r=dict(tag=tag,source=source,image=image,option=opt,rep=rep,seed=seed,n=len(z),na=len(s.a),nb=len(s.b),nw=len(s.w),near=s.near,**a)
        results.append(r)
        print(tag,image,opt,rep,code,round(a['logz'],5),round(a['ess'],1),a['jitter'],a['f50'],a['beta50'],a['width50'],flush=True)
        if code in ('gauss','dark','angles','mix','simple'):post['v'+code]=g
    if source=='deep'and image=='main'and opt in ('main','tight','loose','plate2','gaia'):
        np.savez_compressed(PATH/f'joint_{tag}_{opt}_{rep}.npz',p=p,m=m,z=z[:,:4],origin=j,**post)
    save(TEST/f'fit_{tag}_{image}_{opt}_{rep}.csv',results)
if __name__=='__main__':
    tag,source,images,options,power,models,fold=sys.argv[1:8]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    keys=[(k,l)for k in images.split(',')for l in options.split(',')]
    image,opt=keys[i%len(keys)]
    evaluate(tag,source,image,opt,int(power),i//len(keys),models.split(','),fold)
