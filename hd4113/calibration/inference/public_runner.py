"""Offline reproduction and verification of the public-data posterior for HD 4113.

Examples, from the unpacked public_fit directory
  python3 run.py check
  python3 run.py sample --workers 4 --output repeat
  python3 run.py summarize --output repeat
"""
import os
import sys
for env in ['MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[env]='1'
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse, json, hashlib, subprocess
import numpy as np
from engine import Model, trace, reconstruct, sample, values, summary, REFERENCE

BASE=Path(__file__).resolve().parent
LIB=BASE/'public_likelihood.so'
def load(file):return json.loads((BASE/file).read_text())
def build():
    flags=[]
    if sys.platform=='darwin':
        sdk=subprocess.check_output(['xcrun','--show-sdk-path'],text=True).strip()
        flags=['-isysroot',sdk,'-isystem',sdk+'/usr/include/c++/v1']
    path=LIB.with_name('build-'+str(os.getpid())+'.so')
    subprocess.run([os.environ.get('CXX','c++'),*flags,'-O3','-std=c++17','-fPIC','-shared',
                    str(BASE/'likelihood.cpp'),'-o',str(path)],check=True)
    path.replace(LIB)


def open_model():
    meta=load('inputs.json');config=load('config.json')
    assert config['source']=='public_esa' and config['case']=='joint'
    assert meta['rv_keys']==['C98','C07','C14','Keck1','Keck2']
    with np.load(BASE/'matrix.npz') as f:
        rows=f['rows']
        cov=f['cov']
        np.testing.assert_array_equal(REFERENCE,f['reference'])
        sig=float(f['colour_sigma'])
    digest=hashlib.sha256(rows.tobytes()+cov.tobytes()).hexdigest()
    assert digest==config['matrix']==meta['matrix_sha256']
    np.testing.assert_array_equal(np.bincount(rows[:,1].astype(int)),[459,679,97,12])
    return Model((rows,meta,None),shared=True,hip=True,library=LIB,fit_ccd=True,
             variable_rv=True,colour_sigma=sig,image_covariance=cov,state_jd=meta['reference_jd'])


def check():
    mod=open_model()
    saved=load('summary.json')
    assert saved['sampling']['proposal_sha256']==hashlib.sha256((BASE/'proposal.npz').read_bytes()).hexdigest()
    with np.load(BASE/'param_draws.npz') as f:
        p=f['p'];lp=f['lp']
    assert p.shape==(24,800,23)
    score=mod(p.reshape(-1,23))
    err=abs(score-lp.ravel()).max()
    assert err<2.e-5,(err,'log density')
    result=values(p.reshape(-1,23),mod)
    with np.load(BASE/'joint_draws.npz') as f:
        for k,a in result.items():
            np.testing.assert_allclose(a,f[k],rtol=1.e-9,atol=1.e-7)
        retro=np.mean(f['mutual']>90.)
        for k in ('m_b','m_C','i_b','i_C','mutual','P_b','e_b','parallax'):
            median=np.median(f[k])
            a=saved['diagnostics'][k]['q']
            assert abs(median-a[2])<.04*(a[3]-a[1]),k
            print(k,'every twentieth draw',round(float(median),6),'full chain',round(a[2],6),flush=True)
        assert abs(retro-saved['probabilities']['retrograde'])<.01
        # Reproduce random linear coefficients at every twentieth retained
        # step by replaying the random draws for one full chain.
        seed=saved['sampling']['seed']+3700
        rng=np.random.default_rng(seed)
        n=saved['sampling']['keep']
        z=rng.normal(size=(n,11))[::20]
        u=rng.normal(size=(n,mod.nr))[::20]
        class Replay:
            def __init__(self):self.pool=iter([z,u])
            def normal(self,size):
                b=next(self.pool)
                assert size==b.shape
                return b
        a,_=reconstruct(mod,p[0],score[:800],Replay())
        for k in a:
            np.testing.assert_allclose(f[k][:800],a[k],atol=2.e-6,rtol=1.e-9)
    print('Verified',score.size,'log densities, largest absolute error',float(err),
          'and',len(a),'fields on 800 joint draws',flush=True)


def worker(arg):
    path,i,n=arg
    info=load('config.json')
    m=open_model()
    sample(path,m,i,n=6,steps=n+info['burn'],seed_offset=info['seed'])
    return i


def rerun(path,workers,n):
    if n<200 or n%20:raise ValueError('Use a multiple of 20, at least 200 retained steps')
    path.mkdir(exist_ok=False,parents=True)
    (path/'proposal.npz').write_bytes((BASE/'proposal.npz').read_bytes())
    info=load('config.json')
    info['keep']=n
    (path/'config.json').write_text(json.dumps(info,indent=2)+'\n')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(worker,[(path,i,n) for i in range(4)]))
    summarize(path)


def summarize(path):
    info=json.loads((path/'config.json').read_text())
    m=open_model()
    state={}
    for i in range(4):
        p,lp,_=trace(path/f'production{i}.npz',info)
        for j in range(len(p)):
            rng=np.random.default_rng(info['seed']+3700+6*i+j)
            a,_=reconstruct(m,p[j],lp[j],rng)
            a['logposterior']=lp[j]
            for k,x in a.items():state.setdefault(k,[]).append(x)
    stats={k:summary(np.array(x)) for k,x in state.items() if k!='node_b_360'}
    prob=np.mean(np.asarray(state['mutual'])>90.)
    np.savez_compressed(path/'posterior.npz',**state)
    result=dict(retrograde=float(prob),diagnostics=stats)
    (path/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('P(mutual > 90 deg)',prob,'max Rhat',max(x['rhat'] for x in stats.values()),
          'min bulk ESS',min(x['bulk'] for x in stats.values()),
          'min tail ESS',min(x['tail'] for x in stats.values()),flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['check','sample','summarize'])
    cli.add_argument('--workers',type=int,choices=range(1,5),default=2)
    cli.add_argument('--output',type=Path,default=Path('repeat'))
    cli.add_argument('--keep',type=int,default=16000)
    args=cli.parse_args()
    if not __debug__:raise SystemExit('Disable PYTHONOPTIMIZE to keep the numerical checks active')
    build()
    if args.mode=='check':check()
    elif args.mode=='sample':rerun(args.output.resolve(),args.workers,args.keep)
    else:summarize(args.output.resolve())
