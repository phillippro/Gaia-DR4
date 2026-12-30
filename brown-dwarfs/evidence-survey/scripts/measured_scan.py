"""Frequency search in the measured imaging data. Calibrate on the actual
cadence, fitted covariance and wide-orbit tangent. Simulate an unrelated
planet on A to expose leakage. Search uses a free circular sky ellipse.
"""
import os,sys,time
task=int(os.environ['SLURM_ARRAY_TASK_ID'])
pilot=sys.argv[1]=='check'
sys.argv=[sys.argv[0],str(task)]
import identifiable as old
import host_linear as l
import numpy as np
from scipy.special import chdtrc
from scipy.stats import binomtest

def search(m,x,H,C,keep,h,y,name,seed,n,dense):
    V,r,info=l.whiten(H,C,y,keep)
    d=m.d
    # Orthogonal normalized column basis is zero for projected directions
    # with no sensitivity. Use relative and absolute singular-value guards.
    T=np.ptp(np.r_[d['ti'],d['tg'],d['tr']])
    count=int(np.ceil((.1-.001)*T*5.)) if dense else 194
    freq=np.unique(np.r_[np.linspace(.001,.1,count+1),1./l.P])
    local=np.isin(freq,1./l.P)
    assert local.sum()==len(l.P)
    rng=np.random.default_rng(seed)
    trial,p,mas,o=old.make_planets(dict(m=m,x=x[:m.nw]),rng,n)
    z=rng.normal(size=(n,len(r)))
    Y=np.vstack((r[None],z,z+trial@V.T))
    # Arrival times and the sign of each velocity are validated by the
    # known-waveform calculation. The B offset acts on B-A alone.
    xs=np.zeros((2,len(Y),len(l.P)));maximum=np.zeros((2,len(Y)));where=np.zeros_like(maximum)
    obs=[];sumrank=np.zeros(2,int);low=np.zeros(2,int)
    for j in range(0,len(freq),128):
        f=freq[j:j+128]
        select=local[j:j+128];tags=np.flatnonzero(local[j:j+128])+j
        pos=np.flatnonzero(np.isin(np.flatnonzero(local),tags))
        A=old.rawstar(m,f)
        B=np.zeros_like(A[:,:,:4]);B[:,:2*m.ni,:]=A[:,:2*m.ni,:4]*np.repeat(d['bb'],2)[None,:,None]
        Ba=V@B
        star=l.orth(V@A)
        both=Ba-star@(star.transpose(0,2,1)@Ba)
        z0=dict(period=1./f)
        for i,b in enumerate((Ba,both)):
            F,S,_=np.linalg.svd(b,full_matrices=False)
            if not i:ref=S[:,0]
            rank=(S>np.maximum(1.e-9,ref[:,None]*1.e-7))
            F*=rank[:,None,:]
            sumrank[i]+=rank.all(1).sum()
            low[i]+=np.sum(~rank.all(1))
            mat=F.transpose(1,0,2).reshape(len(r),-1)
            assert np.isfinite(mat).all()
            for a in range(0,len(Y),384):
                sl=slice(a,min(a+384,len(Y)))
                multiple=(Y[sl]@mat).reshape(len(Y[sl]),len(f),4)
                score=np.einsum('ijk,ijk->ij',multiple,multiple)
                if a==0:z0['same' if i else 'absent']=score[0]
                if len(pos):xs[i,sl,:][:,pos]=score[:,select]
                top=score.argmax(axis=1)
                best=score[np.arange(len(top)),top]
                win=best>maximum[i,sl]
                maximum[i,sl][win]=best[win];where[i,sl][win]=1./f[top[win]]
        for v,a,b in zip(z0['period'],z0['absent'],z0['same']):
            obs.append(dict(task=task,hd=m.k,case=name,period=v,absent=a,same=b))
    assert np.isfinite(xs).all()
    result=[];target=[]
    for j,model in enumerate(['absent','same']):
        for label in ('grid','selected'):
            if label=='grid':power=maximum[j];best=where[j]
            else:
                power=xs[j].max(1);best=1./freq[local][xs[j].argmax(1)]
            u=power[0];base=power[1:n+1];leak=power[n+1:]
            count=int((base>=u).sum())
            ci=binomtest(count,n).proportion_ci(.95)
            q=np.sort(base)[int(np.ceil(.99*(n+1)))-1]
            d1=dict(task=task,hd=m.k,case=name,model=model,scope=label,seed=seed,n=n,
                 probes=(len(freq)if label=='grid'else len(l.P)),full_rank=sumrank[j],low_rank=low[j],
                 peak=best[0],observed=u,p_local_4=chdtrc(4,u),exceed=count,p_max=(1+count)/(1+n),
                 lower=ci.low,upper=ci.high,q=q,fp_A=np.mean(leak>q),fp_normal=np.mean(base>q),
                 peak_at_A=np.mean((leak>q)&(abs(best[n+1:]/p-1.)<=.1)),
                 high_miss=np.mean(leak[mas>1.]>q),low_miss=np.mean(leak[mas<=1.]>q))
            result.append(dict(**d1,**info))
        for per,a in zip(1./freq[local],xs[j].T):
            target.append(dict(task=task,hd=m.k,case=name,model=model,period=per,
                observed=a[0],p_local_4=chdtrc(4,a[0]),p_max=(1+np.sum(maximum[j,1:n+1]>=a[0]))/(n+1),
                p_selected=(1+np.sum(xs[j,1:n+1].max(1)>=a[0]))/(n+1),
                fp_planet=np.mean(a[n+1:]>l.LEVEL),fp_noise=np.mean(a[1:n+1]>l.LEVEL)))
    return result,target,obs

def run():
    m,x,h,H,C,kp,label,chi=old.model()
    y=np.r_[m.y-m.predict(x,h)[0],m.d['ma']-x[12 if m.known else 6]]
    seed=7531013+task
    start=time.perf_counter()
    g,t,p=search(m,x,H,C,kp,h,y,label,seed,512 if pilot else 8192,not pilot)
    prefix='frequency_probe_'if pilot else 'frequency_'
    name=prefix+str(task)
    for z in g:print(task,z['scope'],z['model'],z['peak'],z['observed'],z['p_max'],z['fp_A'],flush=True)
    print('sec',time.perf_counter()-start,flush=True)
    l.emit(name+'_tests',g);l.emit(name+'_single',t)
    if task in (7,15,3,10,11):l.emit(name+'_curve',p)
if __name__=='__main__':run()
