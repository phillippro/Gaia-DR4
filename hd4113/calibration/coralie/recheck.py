"""Improve overlap of count-matched CCD tests using more posterior draws."""
from concurrent.futures import ProcessPoolExecutor
import json, argparse
from dataset import assemble, OUTPUT
from sampling import values
from sensitivity import unthinned
from stress import describe, show
import numpy as np


def reweight(arg):
    name,stride=arg
    target=OUTPUT/'refinements'/f'{name}_{stride}.json'
    if not target.is_file():
        params,lp=unthinned('extended',stride)
        p=params.reshape(-1,params.shape[-1])
        d=values(p,assemble())
        if name.startswith('thin_'):
            m=assemble('extended','joint_thin',seed=int(name.split('_')[1]))
            assert m.meta['n_gaia']==552
        elif name.startswith('periodout_'):
            m=assemble('extended',drop_period=int(name.split('_')[1]))
        elif name=='gravity_wide':
            m=assemble('extended','joint_gravity_wide')
        else: raise ValueError(name)
        lw=m(p)-lp.ravel()
        r=describe(d,lw)
        r['stride']=stride
        target.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    else:r=json.loads(target.read_text())
    show(name,r)
    return r


def run(workers,stride):
    out=OUTPUT/'refinements'
    out.mkdir(exist_ok=True)
    trials={}
    for suite in ['subsets','periodout','screen']:
        path=OUTPUT/('extended_'+suite+'.json')
        if not path.exists(): continue
        a=json.loads(path.read_text())['results']
        for k,r in a.items():
            if k.startswith(('thin_','periodout_')) or k=='gravity_wide':
                trials[k]=r
    names=sorted([k for k,v in trials.items() if v['check']['weak_overlap']],key=lambda k:trials[k]['check']['ess'])
    print('Refining',names,flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name,value in zip(names,pool.map(reweight,[(k,stride) for k in names])):
            trials[name]=value
    weak=[k for k,v in trials.items() if v['check']['weak_overlap']]
    print('remaining limited overlap',weak,flush=True)
    (OUTPUT/'extended_rechecked.json').write_text(json.dumps(dict(weak=weak,results=trials),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--workers',type=int,default=2)
    cli.add_argument('--stride',type=int,default=8)
    args=cli.parse_args()
    run(args.workers,args.stride)
