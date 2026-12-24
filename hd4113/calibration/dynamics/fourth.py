"""Independent numerical double averaging and optional fourth-order checks."""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
import json
import time
from functools import lru_cache
import numpy as np
from scipy.special import eval_legendre
from variants import draws
from secular import (HERE, BASE, MJ, OUT, parameters, subset, take, axes, sha, lib, field, NAMES)


@lru_cache(None)
def fourth_lib():
    so = ct.CDLL(str(OUT/'fourth.so'))
    for name in ['batch','field']:
        func=getattr(so,name)
        base=getattr(lib(),name)
        func.argtypes=base.argtypes
        func.restype=base.restype
    return so


def fourth_parameters(d):
    m0, m1 = d['star'], d['m_b']/MJ
    extra = (d['a_b']/d['a_C'])**2*(1.-3*m0*m1/(m0+m1)**2)
    return np.column_stack((parameters(d),extra))


def field4(v):
    v=np.ascontiguousarray(v,dtype='d')
    assert v.shape==(18,)
    dy,grad=np.empty(12),np.empty(12)
    H=fourth_lib().field(v.ctypes.data,dy.ctypes.data,grad.ctypes.data)
    return H,dy,grad


def average(d, n=128):
    """Direct product quadrature in two eccentric anomalies, independent of moments."""
    assert len(d['star'])==1
    angle=(np.arange(n)+.5)*2*np.pi/n
    def positions(name):
        p,q,_=axes(d,name)
        e=d['e_'+name][0]
        return ((np.cos(angle)-e)[:,None]*p+np.sqrt(1-e*e)*np.sin(angle)[:,None]*q,
                1-e*np.cos(angle))
    inner,r=positions('b')
    outer,R=positions('C')
    dot=inner@outer.T/(r[:,None]*R[None,:])
    v=fourth_parameters(d)[0]
    return np.array([-coeff*np.mean(eval_legendre(ell,dot)*r[:,None]**(ell+1)/R[None,:]**ell)
                    for ell,coeff in [(2,1.),(3,v[12]),(4,v[17])]])


def check(d):
    max_dh=np.zeros(3)
    max_grad=0.
    for i,v in enumerate(fourth_parameters(d)):
        a=v.copy()
        a[13]=0.
        b=a[:17].copy()
        b[12]=0.
        h2=field(b)[0]
        h3=field(a[:17])[0]
        h4=field4(a)[0]
        approx=np.array([h2,h3-h2,h4-h3])
        exact=average(take(d,i))
        max_dh=np.maximum(max_dh,abs(approx-exact))
        _,dy,grad=field4(v)
        num=np.array([(field4(v+x)[0]-field4(v-x)[0])/2.e-6 for x in np.eye(18)[:12]*1.e-6])
        max_grad=max(max_grad,float(np.max(abs(num-grad))))
        assert abs(grad@dy)<1.e-12
    np.testing.assert_allclose(max_dh,0,atol=2.e-12)
    assert max_grad<2.e-8
    return dict(max_potential=max_dh.tolist(),max_gradient=max_grad,n=len(d['star']))


def integrate4(params, years=-1e7, qstop=.03, tol=2.e-11, samples=0, workers=3):
    data=np.ascontiguousarray(params,dtype='d')
    assert data.ndim==2 and data.shape[1]==18 and samples!=1 and samples>=0
    result=np.empty((len(data),len(NAMES)+12))
    tracks=np.full((len(data),samples,12),np.nan)
    so=fourth_lib()
    def chunk(i):
        count=min(16,len(data)-i)
        rc=so.batch(count,data[i:].ctypes.data,years,qstop,tol,result[i:].ctypes.data,
                    samples,tracks[i:].ctypes.data if samples else None)
        if rc:
            raise RuntimeError(f'Fourth-order solver failed at {i} with code {rc}')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(chunk,range(0,len(data),16)))
    assert np.isfinite(result).all()
    return dict(**dict(zip(NAMES,result.T)),final=result[:,-12:],track=tracks)


def experiment(case,mode='fourth',n=16800,years=-1.e7,workers=4,qstop=.03,tol=2.e-11):
    dest=OUT/(case+'_'+mode+'.npz')
    if dest.exists():
        raise FileExistsError(dest)
    d=draws(case)
    idx=subset(d,n)
    part=take(d,idx)
    if mode in ('cold4','random4'):
        part['e_b']=np.full(n,.01)
        years=abs(years)
        if mode=='random4':
            part['omega_b']=np.random.default_rng(3158).uniform(-180,180,n)
    inputs=fourth_parameters(part)
    test=check(take(part,np.arange(24)))
    tic=time.monotonic()
    results=integrate4(inputs,years=years,workers=workers,qstop=qstop,tol=tol)
    source=(OUT if case=='nosp' else BASE)/case/'joint_draws.npz'
    meta=dict(case=case,mode=mode,count=n,years=years,qstop_au=qstop,tol=tol,seed=4113,workers=workers,
              seconds=time.monotonic()-tic,source_sha256=sha(source),test=test,
              cpp=sha(HERE/'secular.cpp'),hpp=sha(HERE/'fourth.hpp'),python=sha(__file__))
    np.savez_compressed(dest,idx=idx,meta=json.dumps(meta),**results)
    print(case,mode,'seconds',round(meta['seconds'],1),'e<.1',np.mean(results['t10']>0),
          'e<.5',np.mean(results['t50']>0),'up',np.mean(results['t90']>0),'close',np.mean(results['duration']<abs(years)-.01),
          'max dH',max(results['max_dH']),flush=True)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['fourth','cold4','random4','long4','q02_4','q05_4'])
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    for name in ('global','nohip','nosp'):
        if args.mode in ('fourth','cold4'):
            experiment(name,args.mode,workers=args.workers)
        elif args.mode=='long4':
            experiment(name,args.mode,n=1680,years=-5.e7,workers=args.workers)
        else:
            experiment(name,args.mode,n=3360,workers=args.workers,
                       qstop={'random4':.03,'q02_4':.02,'q05_4':.05}[args.mode])
