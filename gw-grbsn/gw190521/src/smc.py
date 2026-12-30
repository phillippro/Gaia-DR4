"""Adaptive tempered sequential Monte Carlo, with separate training and joint targets.
No published solution, optimized trajectory or Gaia rise measurement seeds the search.
The saved particles all have equal mass before the exact exposure-time correction.
"""
import argparse,time,json
import numpy as np
from scipy.special import logsumexp,softmax
from scipy.stats import qmc
from scipy.optimize import brentq
from phot import ROOT,RES,Event,write
from binaries import Binary,physical,alpha

def stratified(w,rng):
    cs=np.cumsum(w);cs[-1]=1.
    idx=np.searchsorted(cs,(np.arange(len(w))+rng.random(len(w)))/len(w))
    rng.shuffle(idx)
    return idx

def move(x,h,ll,beta,fn,rng,step):
    n=len(x)
    perm=rng.permutation(n)
    slopes=np.array([.09,.21,.063,.10,.18,.15,.058,.11])/(1+9*beta)**.45
    # Each half is updated using only the other (currently frozen) half.
    accepted=generated=0
    for i in [0,1]:
        a=perm[i::2]
        b=perm[1-i::2]
        u=x[a].copy()
        k=len(u)
        if step%4==3:
            # Single-coordinate random walk, including occasional prior-scale jumps.
            j=rng.integers(0,7,k)
            u[np.arange(k),j]+=slopes[j]*rng.normal(size=k)*np.exp(rng.uniform(-1.2,1.3,k))
        elif step%4==1:
            which=rng.integers(0,4,k)
            mask=np.array([[1,1,0,1,1,0,0,0],[0,0,1,0,0,1,1,0],
                         [0,0,0,0,1,1,0,0],[1,0,1,0,0,0,1,0]],bool)[which]
            u+=mask*slopes*rng.normal(size=u.shape)*np.exp(rng.uniform(-1.8,.9,(k,1)))
        else:
            # Symmetric differential proposal and a small symmetric random jitter.
            j=rng.integers(len(b),size=k)
            jj=(j+rng.integers(1,len(b),size=k))%len(b)
            delta=x[b[j]]-x[b[jj]]
            delta[:,3]-=np.round(delta[:,3])
            mask=rng.random(u.shape)<rng.uniform(.2,1.,(k,1))
            mask[np.arange(k),rng.integers(7,size=k)]=True
            jump=2.38/np.sqrt(2*mask.sum(axis=1))
            jump*=np.where(rng.random(k)<.2,.22,1.)
            u+=mask*(delta*jump[:,None]+rng.normal(size=u.shape)*.0007)
        u[:,3]%=1
        ok=np.all((u>=0)&(u<=1),axis=1)
        a=a[ok];u=u[ok]
        if len(u)==0:continue
        H=fn.values(u);generated+=len(u)
        L=fn.logl(u,H)
        sel=np.log(rng.random(len(a)))<beta*(L-ll[a])
        ok=a[sel];accepted+=len(ok)
        x[ok]=u[sel];h[ok]=H[sel];ll[ok]=L[sel]
    # Colour moves require no new integrations of the lens equation.
    u=x.copy()
    u[:,7]=1-abs((u[:,7]+rng.normal(size=n)*(.2 if step%2 else .065))%2-1)
    v=fn.logl(u,h)
    ok=np.log(rng.random(n))<beta*(v-ll)
    x[ok]=u[ok];ll[ok]=v[ok]
    return accepted/n,generated

def path_for(key):
    return RES/('smc_'+key+'.npz')

def run(args):
    tag=('widejoint' if args.wide else 'joint') if args.joint else ('wide' if args.wide else args.case)
    key=tag+'_'+str(args.seed)
    start=time.perf_counter()
    path=path_for(key)
    rng=np.random.default_rng(args.seed)
    n=2**args.power
    ev=Event(args.case)
    b=Binary(ev,args.level,args.tol,args.wide,args.joint)
    print('starting',key,n,len(b.nd.t),flush=True)
    if path.exists() and not args.restart:
        a=np.load(path,allow_pickle=False)
        assert list(a['args'])==[args.power,args.level,args.tol,args.steps,args.ess]
        x=a['x'];ll=a['ll'];h=a['h'];beta=float(a['beta']);lnz=float(a['lnz'])
        rng.bit_generator.state=json.loads(str(a['state']))
        history=json.loads(str(a['history']));parent=a['parent']
    else:
        x=qmc.Sobol(8,scramble=True,seed=args.seed).random_base2(args.power)
        h=b.values(x);ll=b.logl(x,h)
        beta=lnz=0.;history=[];parent=np.arange(n)
    while beta<1.:
        assert np.isfinite(ll).all()
        def f(z):
            w=softmax((z-beta)*ll)
            return 1/(w@w)-args.ess*n
        next_beta=1. if f(1.)>=0 else brentq(f,beta,1.)
        delta=(next_beta-beta)*ll
        lnz+=logsumexp(delta)-np.log(n)
        w=softmax(delta)
        ix=stratified(w,rng)
        x=x[ix];h=h[ix];ll=ll[ix];parent=parent[ix]
        beta=next_beta
        ac=[];ng=0
        for j in range(args.steps):
            accepted,generated=move(x,h,ll,beta,b,rng,j+len(history))
            ng+=generated;ac.append(accepted)
        assert np.isfinite(ll).all()
        pp=physical(x,args.wide)
        hist=dict(stage=len(history),beta=beta,lnz=lnz,mean=np.mean(ll),best=np.max(ll),accept=np.mean(ac),
                  ancestors=len(np.unique(parent)),distinct=len(np.unique(x[:,:7],axis=0)),calls=ng,invalid=int(b.invalid),
                  median_q=np.median(np.exp(pp[:,1])),median_te=np.median(np.exp(pp[:,5])))
        history.append(hist)
        tmp=ROOT/'tmp'/path.name
        np.savez_compressed(tmp,x=x,h=h,ll=ll,beta=beta,lnz=lnz,parent=parent,state=json.dumps(rng.bit_generator.state),
                 history=json.dumps(history),args=[args.power,args.level,args.tol,args.steps,args.ess])
        tmp.replace(path)
        write('steps_'+key+'.csv',history)
        print(key,len(history),'beta %.4f lnZ %.3f E[ll] %.2f best %.2f acc %.3f distinct %d families %d seconds %.1f'%
            (beta,lnz,hist['mean'],hist['best'],hist['accept'],hist['distinct'],hist['ancestors'],time.perf_counter()-start),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('seed',type=int)
    p.add_argument('--case',default='base')
    p.add_argument('--level',default=1,type=int)
    p.add_argument('--power',default=11,type=int)
    p.add_argument('--steps',default=10,type=int)
    p.add_argument('--tol',default=.002,type=float)
    p.add_argument('--ess',default=.70,type=float)
    p.add_argument('--joint',action='store_true')
    p.add_argument('--wide',action='store_true')
    p.add_argument('--restart',action='store_true')
    args=p.parse_args()
    assert not ((args.wide or args.joint) and args.case!='base')
    run(args)
