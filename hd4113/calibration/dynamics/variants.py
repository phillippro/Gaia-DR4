"""Alternative joint fits and model checks using the same trajectory definitions."""
import json
import time
import numpy as np
from secular import (BASE, OUT, HERE, sha, take, load, parameters, integrate, subset)


def draws(case):
    if case!='nosp':
        return load(case)
    with np.load(OUT/'nosp/joint_draws.npz') as z:
        return {**{k:z[k] for k in z.files},
                'chain':np.repeat(np.arange(24),700),'step':np.tile(2000+np.arange(700)*20,24)}


def extra(case, mode, count, years=1.e7, workers=3, tol=2.e-12):
    path=OUT/f'{case}_{mode}.npz'
    if path.exists():
        raise FileExistsError(path)
    d=draws(case)
    source=(OUT if case=='nosp' else BASE)/case/'joint_draws.npz'
    idx=subset(d,count)
    part=take(d,idx)
    if mode=='cold':
        part['e_b']=np.full(count,.01)
    p=parameters(part)
    signed=years if mode=='cold' else -years
    start=time.monotonic()
    r=integrate(p,signed,.03,tol,workers=workers)
    meta=dict(case=case,mode=mode,count=count,years=signed,qstop_au=.03,tol=tol,seed=4113,
              workers=workers,seconds=time.monotonic()-start,source_sha256=sha(source),
              cpp=sha(HERE/'secular.cpp'),python=sha(HERE/'secular.py'),variants=sha(__file__))
    np.savez_compressed(path,idx=idx,**r,meta=json.dumps(meta))
    print(case,mode,'close',np.mean(r['duration']<years-.1),'e<.1',np.mean(r['t10']>0),
          'e<.5',np.mean(r['t50']>0),'e=.9 upcross',np.mean(r['t90']>0),flush=True)


if __name__=='__main__':
    for mode in ['past','cold']:
        extra('nosp',mode,16800)
