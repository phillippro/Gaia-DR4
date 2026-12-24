"""Test a matched-field shared-transit scale on the same control and physical chains."""
import json, argparse
import numpy as np
from dataset import OUTPUT, assemble
from sampling import values, start, finish, FITS
from sensitivity import unthinned
from stress import describe, show
from evidence import evidence

def settings():
    source=OUTPUT/'gates'
    read=lambda f:json.loads((source/f).read_text())
    fixed=read('transit_test.json')['acceleration']['best_common_uas']
    increment=read('fit.json')['pooled']['pooled_increment']
    return dict(fixed=.001*fixed,rare_uas=increment)


def refit(control,workers):
    name='extended_field'+('_gaia0' if control else '')
    case='joint_gaia0' if control else 'joint'
    start(name,'extended',case,keep=16000,workers=workers,**settings())
    finish(name,workers=workers)
    d=json.loads((FITS/name/'summary.json').read_text())['diagnostics']
    assert all(x['rhat']<1.01 and min(x['bulk'],x['tail'])>400 for x in d.values())


def fit(label):
    source=OUTPUT/'gates'
    opts=settings()
    tests={}
    for name,case in [('extended','joint'),('extended_gaia0','joint_gaia0')]:
        p,lp=unthinned(name,20)
        p=p.reshape(-1,p.shape[-1])
        base=assemble('extended',case)
        np.testing.assert_allclose(base(p[::91]),lp.ravel()[::91],rtol=0.,atol=1.e-7)
        samples=values(p,base)
        target=assemble('extended',case,**opts)
        g=base.rows[:,1]==1
        assert np.sum(target.rows[g,3]!=base.rows[g,3])==25
        np.testing.assert_array_equal(target.rows[~g],base.rows[~g])
        lw=target(p)-lp.ravel()
        result=describe(samples,lw)
        result.pop('J_Gaia')
        show(name,result)
        tests[name]=result
        np.savez_compressed(OUTPUT/f'{name}_weights_{label}.npz',logw=lw,
                 chain=np.repeat(np.arange(24),len(p)//24))
    z=evidence('extended',label)
    tests['evidence']=z
    tests['settings']=opts
    (source/'shared.json').write_text(json.dumps(tests,indent=2,allow_nan=False)+'\n')
    if not z['good_overlap']:
        print('Require dedicated posterior fits',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refit',choices=['control','physical'])
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if args.refit:refit(args.refit=='control',args.workers)
    else:fit('field_fixed')
