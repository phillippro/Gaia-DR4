"""Numerical and provenance checks for a completed run."""
from validate import OUT, m, ROOT, sig, np, CACHE, json, folds, evaluate, design
import pandas as pd
import hashlib
from zipfile import ZipFile

def main():
    field=ROOT/'field'
    for j in range(4):
        with ZipFile(field/f'group{j}.zip') as z:assert z.testzip() is None
    ctr=pd.read_csv(OUT/'controls.csv')
    assert len(ctr)==60 and ctr.source_id.is_unique and ctr.use.sum()==13
    assert 1310908754150989824 not in set(ctr.source_id)
    al=pd.read_csv(OUT/'target.csv')
    assert len(al)==116 and al.nccd.sum()==1030
    x=pd.read_csv(OUT/'all_fits.csv')
    chosen=pd.read_csv(OUT/'chosen.csv')
    assert len(x)==144 and len(chosen)==36
    assert x.groupby(['mode','k','fold']).size().eq(4).all()
    assert x[x.status==0].nfev.ge(320).all()
    best=x.loc[x.groupby(['mode','k','fold']).chi.idxmin()].filename
    assert set(best)==set(chosen.filename)
    max_replay=0.
    for row in chosen.itertuples():
        with np.load(CACHE/row.filename) as z:
            train=folds!=row.fold
            model=m.Model(row.k)
            r,diff,b,fg=evaluate(model,z['x'],train,design(row.mode),detail=True)
            err=np.max(np.abs(diff-z['diff']))
            assert err<1e-6 and np.isclose(r@r,row.chi,rtol=1e-5)
            max_replay=max(max_replay,err)
    pred=pd.read_csv(OUT/'predictions.csv')
    summary=pd.read_csv(OUT/'scores.csv')
    for mode,q in pred.groupby('mode'):
        assert len(q)==116 and set(q.transit_id)==set(al.transit_id)
        assert np.array_equal(q.fold,folds)
        for k in (3,22):
            expected=chosen[(chosen.k==k)&(chosen['mode']==mode)].test.sum()
            assert np.isclose(expected,((q[f'err{k}']/sig)**2).sum())
        assert np.isclose(q.gain.sum(),summary[(summary.selection=='best')&(summary['mode']==mode)].delta.iloc[0])
    nscans=0
    for p in OUT.glob('scans_*.csv'):
        for row in pd.read_csv(p).itertuples():
            nscans+=1
            with np.load(OUT/f'scan_{row.model}_{row.mode}_{row.chain}.npz') as z:
                assert np.isclose(1/z['freq'][z['power'].argmax()],row.peak_d)
                for method in (['gauss','empirical','day'] if row.mode=='field' else ['gauss']):
                    assert len(z[method])==4000 and np.isfinite(z[method]).all()
                    for key in 'abcd':
                        calc=(1+np.count_nonzero(z[method]>=getattr(row,'power_'+key)))/4001
                        assert abs(calc-getattr(row,'fap_'+method+'_'+key))<1e-10
    assert nscans==(24 if 'gate' in json.loads((OUT/'prior.json').read_text()) else 21)
    for row in pd.read_csv(OUT/'paired.csv').itertuples():
        with np.load(OUT/f'paired_{row.chain}.npz') as z:
            for key,col in [('baseline','base'),('extended','free')]:
                assert len(z[key])==4000
                assert sum(z[key]>=row.power)==getattr(row,'exceed_'+col)
                assert np.isclose((1+sum(z[key]>=row.power))/4001,getattr(row,'fap_'+col))
    dyn=pd.read_csv(OUT/'dynamics.csv')
    assert len(dyn)==12 and set(dyn.filename)==set(chosen[chosen.fold==-1].filename)
    for row in dyn.itertuples():
        with np.load(CACHE/row.filename) as z:assert hashlib.sha256(z['x'].tobytes()).hexdigest()==row.fit_sha256
    result=dict(status='pass',field_sources=len(ctr),tight_sources=int(ctr.use.sum()),fits=len(x),
                selected=len(chosen),max_replay_difference_mas=float(max_replay),scans=nscans,
                held_out_per_model=116,dynamics_runs=len(dyn))
    print(result)
    (OUT/'verified.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
