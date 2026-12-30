"""USco 1610-1913 imaging prediction, without using the Gaia epochs.

The old 9-hole point and the three new direct-image positions give
an angular trajectory. The total mass and distance are uncertain scales.
The coordinates of B are reserved for independent comparisons later.
"""
import ao_motion as dm
from ao_motion import *
from scipy.special import ndtr
US=AO/'upper'
PATH=BASE/'usco'
U0=rd(AO/'us_epoch.csv')
S0=rd(AO/'us_series.csv')
PLX=7.175
dm.pi=PLX
def series(code,wide=False):
    a=U0[1:]if wide else U0
    times=np.array([(float(r['mjd'])-REF)/Y for r in a])
    z=[];s=[]
    for r in a:
        h=r['series']=='mask'
        if h:
            z.append([float(r['E']),float(r['N'])])
            s.append(.5 if code=='formal'else (1.6 if code=='weak'else 1.))
        else:
            d=r['date']
            g=next(x for x in S0 if x['date']==d and x['band']=='Kp'and x['model']==(code if code in ('nosky','curve','wings','gradient')else 'native'))
            p=('wide_' if wide else 'close_')+(code if code in ('raw','other','header','flip','noscale')else 'sky')+'_'
            z.append([float(g[p+k])for k in ('E','N')])
            s.append(1.25 if code=='formal'else (5. if code=='weak'else 2.6))
    return times,np.array(z),np.array(s)
def logprior(u,prior):
    # Proper densities in log total mass, including the Jacobian.
    z=(u>=.4)&(u<=1.65)
    if prior=='flat':return np.where(z,-np.log(np.log(1.65/.40)),-np.inf)
    m=.95;w=.16
    return np.where(z,np.log(np.maximum(u,1.e-300)/(w*np.sqrt(T)*(ndtr((1.65-m)/w)-ndtr((.4-m)/w))))-.5*((u-m)/w)**2,-np.inf)
def gen(code,pow2,rep,tag,nout):
    t,z,s=series(code)
    cov=np.diag(s*s)+.6**2*np.outer([0,1,1,1],[0,1,1,1])
    if code=='last':
        tx,zx,sx=t[-1],z[-1],s[-1];t=t[:-1];z=z[:-1];cov=cov[:-1,:-1]
    if code=='mask':
        tx,zx,sx=t[0],z[0],s[0];t=t[1:];z=z[1:];cov=cov[1:,1:]
    seed=zlib.crc32(f'Upper_{code}_{rep}_{tag}'.encode())
    rng=np.random.default_rng(seed)
    x=qmc.Sobol(7,seed=seed).random_base2(pow2)
    N=len(x)
    a=[projection(t,z,cov,x[i:i+4096],np.log(3000./12.))for i in range(0,N,4096)]
    P0,m,g,c,alpha,chi=[np.concatenate(y)for y in zip(*a)]
    test=validate(t,z,cov,P0,g)
    m=m/J
    rows=[];post=[]
    for prior in ('mass','flat'):
        log=g+logprior(m,prior)
        w=np.exp(log-logsumexp(log))
        keep=log>np.max(log)-35.
        R0=P0[keep];v=w[keep];v/=v.sum()
        at=predict(R0,np.array([0.]))[:,0];pm=predict(R0,np.array([0.]),True)[:,0]
        X=dict(period=R0[:,0],ecc=R0[:,1],sma=alpha[keep]/PLX,mass=m[keep],cos=c[keep],
               peri=alpha[keep]*(1.-R0[:,1])/PLX,posE=at[:,0],posN=at[:,1],pmE=pm[:,0],pmN=pm[:,1])
        if code in ('last','mask'):
            y=predict(R0,np.array([tx]))[:,0]
            X.update(testE=y[:,0],testN=y[:,1],dist=np.linalg.norm(y-zx,axis=1))
        info=dict(tag=tag,code=code,rep=rep,prior=prior,seed=seed,n=N,nkeep=keep.sum(),
           val=test,logz=logsumexp(log)-np.log(N),ess=1./(w@w),maxw=w.max(),masslow=w@(m<.80))
        for k,j in X.items():qstats(info,k,j,v)
        # Equal-weight, stratified draws are used inside this scramble alone.
        ind=np.searchsorted(np.cumsum(v),(np.arange(nout)+rng.random())/nout)
        rng.shuffle(ind)
        info['distinct']=len(np.unique(ind))
        if prior=='mass' or code=='main':
            np.savez_compressed(PATH/f'{tag}_{code}_{rep}_{prior}.npz',p=R0[ind],m=m[keep][ind],origin=np.flatnonzero(keep)[ind])
        rows.append(info)
        print(tag,code,rep,prior,N,info['logz'],info['ess'],info['period50'],info['pmE50'],info['pmN50'],flush=True)
    save(US/f'image_{tag}_{code}_{rep}.csv',rows)
if __name__=='__main__':
    US.mkdir(exist_ok=True,parents=True);PATH.mkdir(exist_ok=True,parents=True)
    task=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,codes,size,power=sys.argv[1:5];ls=codes.split(',')
    gen(ls[task%len(ls)],int(power),task//len(ls),tag,int(size))
