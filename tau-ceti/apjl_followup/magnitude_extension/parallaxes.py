"""Parallax dispersion versus period and magnitude, conditional on OA selection.

Use all_source_astrometry in place of the adopted gaia_source value. Common data
make the quadratic error normalization descriptive, not an independent z score.
"""
import numpy as np, pandas as pd
from select_sample import DATA, RAW, BASE, read, save
from detector_pairs import order_stat
from directions import labels
from scipy.stats import spearmanr

def make(full=False):
    a=read(DATA/'sky_directions.tsv')
    single=pd.concat([read(RAW/f'single_{i}.csv') for i in range(5)])
    ids=set(read(BASE/'out/oa_elements.tsv').source_id)|set(read(DATA/'sample.tsv').source_id)
    assert len(single)==len(ids)==723 and set(single.source_id)==ids
    if full:
        main=read(RAW/'all_main.csv')
        supp=read(RAW/'all_supp.csv')
        complete=pd.concat([main,supp])
        assert len(main)==19348 and len(supp)==221 and complete.source_id.is_unique
        assert set(complete.source_id)==set(a.source_id)
        repeated=complete.set_index('source_id').loc[single.source_id]
        for k in repeated.columns:
            np.testing.assert_allclose(repeated[k].values,single[k].values,rtol=1.e-12)
        single=complete
    assert single.astrometric_params.eq(95).all()
    x=a.merge(single,on='source_id',suffixes=('_oa','_single'),validate='one_to_one')
    assert len(x)==(19569 if full else 723)
    for k in ('oa','single'):
        assert x['parallax_error_'+k].gt(0).all() and x['parallax_'+k].notna().all()
    x['delta']=x.parallax_oa-x.parallax_single
    x['D']=x.delta/np.hypot(x.parallax_error_oa,x.parallax_error_single)
    x['abs_D']=abs(x.D)
    x['near']=(x.period>=350.)&(x.period<380.)
    x['abs_delta']=abs(x.delta)
    save('parallax_full' if full else 'parallax_sample',x[['source_id','run','G','period','center','near','band','parallax_oa','parallax_error_oa',
        'parallax_single','parallax_error_single','astrometric_params','astrometric_n_good_obs_al_single',
        'ruwe','D','delta','abs_D','S','uniform_parallax_loss']])
    records=[]
    for run,q in x.groupby('run'):
        for label,g in labels(q):
            for selection,t in [('central',g[g.center]),('shoulders',g[~g.center]),('350_380',g[g.near])]:
                if len(t)==0:continue
                med=t.D.median()
                lower,upper=order_stat(t.abs_D)
                records.append(dict(run=run,band=label,selection=selection,n=len(t),signed=med,
                    med_abs=t.abs_D.median(),lo=lower,hi=upper,MAD=(t.D-med).abs().median(),
                    physical_uas=1000.*t.abs_delta.median(),med_s=t.S.median(),npos=(t.S>0).sum(),
                    rho_S=spearmanr(t.abs_D,t.S)[0] if len(t)>4 else np.nan,
                    rho_abs_S=spearmanr(t.abs_D,abs(t.S))[0] if len(t)>4 else np.nan,
                    rho_loss=spearmanr(t.abs_D,t.uniform_parallax_loss)[0] if len(t)>4 else np.nan))
    y=pd.DataFrame(records)
    save('parallax_full_summary' if full else 'parallax_summary',y)
    print(y[y.band.isin(['G<3.81','4-6','G>=6','9-12','12-15','15-18'])].round(3).to_string(index=False))

if __name__=='__main__':
    make(False)
    make(True)
