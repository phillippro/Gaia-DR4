"""Optional re-extraction from the pinned public Gaia DR4 measurement cache.

Example: python3 prepare.py --validation /path/to/tau-ceti/validation
Regeneration uses the same 58 training stars and the fixed 25-star split.
"""
from pathlib import Path
from hashlib import sha256
import sys, json, argparse, platform
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
D=ROOT/'inputs'
METHODS=('median','weighted')
TAU='2452378776434477184'
P=(160.,385.2,642.)
ROWS=['east','north','mu_e','mu_n','pf']


def save(name,data):
    D.mkdir(exist_ok=True)
    pd.DataFrame(data).to_csv(D/(name+'.tsv'),sep='\t',index=False,float_format='%.17g')


def read(path):
    return pd.read_csv(path,sep='\t',dtype={'source_id':str,'transit_id':str},float_precision='round_trip')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pinned(val):
    names=json.loads((val/'results/bright/summary.json').read_text())['digests']
    for k,v in names.items():
        assert digest(val/k)==v,k
    assert digest(ROOT/'Plan.md')=='5b88275ca15f6be595c380e7271e2dfd14cb7c0201fbff574786239aec6bb196'
    for k in ['results/bright/summary.json','results/bright/roster.tsv','results/bright/model.tsv',
              'results/bright/test_stars.tsv','results/bright/target.tsv','results/bright/search.tsv']:
        names[k]=digest(val/k)
    return names


def extract(val,test,train,pool,models):
    import data,bright,fetch
    br=val/'results/bright'
    hashes=pinned(val)
    orig=json.loads((val/'inputs.json').read_text())['files']
    for f in ['astro.csv','bright.csv']:
        fetch.verify((val/'work'/f).read_bytes(),orig[f])
    real=json.loads((val/'bright_inputs.json').read_text())['tables']
    for sid in real:
        assert digest(val/'work/bright'/(sid+'.csv'))==real[sid]
    expected=read(br/'roster.tsv')
    assert len(expected)==93 and len(real)==83
    for part,df,n in [('train',train,58),('test',test,25)]:
        assert df.source_id.tolist()==expected.query("status=='included' and split==@part").source_id.tolist()
        assert len(df)==n and TAU not in set(df.source_id)
    assert set(train.source_id).isdisjoint(test.source_id)
    pool=dict(pool)
    pool[TAU]=data.Epochs(val/'work/astro.csv')
    info=pd.read_csv(val/'work/bright.csv',dtype={'source_id':str}).set_index('source_id').loc[TAU]
    tau=pd.DataFrame([dict(source_id=TAU,split='target',phot_g_mean_mag=info.phot_g_mean_mag,bp_rp=info.bp_rp,ruwe=info.ruwe)])
    sample=pd.concat([test,tau],ignore_index=True)
    locked=read(br/'model.tsv')
    save('training',train[['source_id','phot_g_mean_mag','bp_rp','median_offset','weighted_offset']])
    save('selection',expected[['source_id','status','split']])
    ref=read(br/'test_stars.tsv').query("calibration=='affine'")
    target=read(br/'target.tsv')
    cv=read(br/'search.tsv')
    save('reference_test',ref)
    save('reference_target',target)
    save('reference_search',cv)
    x=bright.design(sample.phot_g_mean_mag,sample.bp_rp)
    for m in METHODS:
        b,s,mid,med=models[m]
        np.testing.assert_allclose(np.r_[b,mid],locked[locked.method==m].value,rtol=1e-8)
        sample[m+'_prediction']=x@b
        sample[m+'_constant']=mid
        np.testing.assert_allclose((x@b)[:-1],ref[ref.method==m].set_index('source_id').loc[test.source_id].prediction,atol=1e-6)
        np.testing.assert_allclose((x@b)[-1],target[target.method==m].offset,atol=1e-6)
    save('sample',sample[['source_id','split','phot_g_mean_mag','bp_rp','ruwe','median_prediction',
                           'weighted_prediction','median_constant','weighted_constant']])
    save('models',locked)
    visits=[]
    held=[]
    for k,sid in enumerate(sample.source_id,1):
        s=pool[sid]
        v=pd.DataFrame(s.h,columns=ROWS)
        v['source_id']=sid
        v['transit_id']=s.ids
        v['year_offset']=s.time
        v['group']=s.groups
        v['ccd']=s.mask.sum(axis=1)
        v['ac_factor']=s.d.parallax_factor_ac.to_numpy()
        v['sat_fraction']=np.sum(s.sat&s.mask,axis=1)/v.ccd
        for m,y in s.reduce()[-1].items():
            v[m]=1000*y
        visits.append(v)
    save('visits',pd.concat(visits,ignore_index=True))
    meta=dict(parent='https://github.com/phillippro/Gaia-DR4/tree/934f2b766416e540b7715ae40b532286d3598f0d/tau-ceti/validation',
              parent_sha256=hashes,epoch_sha256={**real,TAU:digest(val/'work/astro.csv')},plan_sha256=digest(ROOT/'Plan.md'),
              python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,bootstrap_seed=bright.SEED,
              n_boot=bright.NBOOT,sample_type='Reused calibration test set, exploratory new endpoint')
    (D/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('All inputs and existing calibration coefficients checked.',flush=True)
    # Export out-of-fold CCD reductions. Each row holds its fold's visit
    # measurements before the astrometric fit. No individual CCD data needed.
    for k,sid in enumerate(sample.source_id,1):
        s=pool[sid]
        for g in np.unique(s.groups):
            yy=s.reduce(s.groups!=g)[-1]
            held.append(pd.DataFrame(dict(source_id=sid,held_out=g,transit_id=s.ids,
                median=1000*yy['median'],weighted=1000*yy['weighted'])))
        if k%5==0:print('Fold reductions',k,flush=True)
    save('folds',pd.concat(held,ignore_index=True))
    print('Complete',len(held),'folds and',len(sample),'stars.',flush=True)


def run(val):
    pinned(val)
    sys.path.insert(0,str(val))
    import bright
    pool0=bright.cache(offline=True)
    pool=bright.collect(pool0,bright.WORK)
    train=pool0.query("status=='included' and split=='train'").copy()
    test=pool0.query("status=='included' and split=='test'").copy()
    for j,row in train.iterrows():
        for k,y in bright.offsets(pool[row.source_id]).items():
            train.loc[j,k]=y
    mod={m:bright.calibrate(train,m,set(test.source_id)|{TAU}) for m in METHODS}
    extract(val,test,train,pool,mod)
    save_bootstrap(mod)


def save_bootstrap(models):
    A={}
    for name in METHODS:
        fit,draws,med,drawmed=models[name]
        for i,x in enumerate(['intercept','G','color']):
            A[name+'_'+x]=draws[:,i]
        A[name+'_median']=drawmed
    save('bootstrap',A)



if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--validation',required=True,type=Path)
    run(p.parse_args().validation.resolve())



