"""Additional diagnostics only. Never used to select a calibration or a period."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from bright import METHODS, collect, design, heldout, huber_batch, offsets
from bright_archive import OUT, WORK, cache
from data import Epochs, TAU
from fetch import ROOT, cache as original_cache
from observations import save


def stress(out=OUT):
    original_cache(ROOT/'work')
    cat = cache()
    target = pd.read_csv(ROOT/'work/bright.csv',dtype={'source_id':str}).set_index('source_id').loc[TAU]
    tx = design(target.phot_g_mean_mag,target.bp_rp)
    curves = heldout(Epochs(ROOT/'work/astro.csv'))
    main = pd.read_csv(out/'target.tsv',sep='\t').query('period_d==0').set_index('method')
    scores = pd.read_csv(out/'scores.tsv',sep='\t').query('calibration=="affine"').set_index('method')
    rows = []
    for assumed in (0.,-100.,100.):
        a = cat.copy()
        a.radial_velocity = a.radial_velocity.fillna(assumed)
        pool = collect(a,WORK)
        train = a[(a.status=='included') & (a.split=='train')]
        test = a[(a.status=='included') & (a.split=='test')]
        x = design(train.phot_g_mean_mag,train.bp_rp)
        u = design(test.phot_g_mean_mag,test.bp_rp)
        fit = pd.DataFrame([offsets(pool[sid]) for sid in train.source_id])
        errors = [heldout(pool[sid]) for sid in test.source_id]
        for m in METHODS:
            y = fit[m+'_offset'].values
            beta = huber_batch(x[None],y[None])
            labels = ['none']
            if assumed==0.:
                # As a separate check, omit each training star in turn.
                idx = np.nonzero(~np.eye(len(x),dtype=bool))[1].reshape(len(x),-1)
                beta = np.vstack([beta,huber_batch(x[idx],y[idx])])
                labels.extend(train.source_id)
            offsets_test = beta @ u.T
            diffs = np.column_stack([e[m].score(z)-e[m].score(0.)
                                     for e,z in zip(errors,offsets_test.T)])
            pred = (beta@tx.T).ravel()
            delta = curves[m].score(pred)-curves[m].score(0.)
            if assumed==0.:
                np.testing.assert_allclose([pred[0],delta[0],np.median(diffs[0])],
                                           [main.loc[m,'offset'],main.loc[m,'delta'],
                                            scores.loc[m,'median_delta']],atol=1.e-6)
            for label,p,d,v in zip(labels,pred,delta,diffs):
                rows.append(dict(method=m,missing_rv_km_s=assumed,omitted_train=label,
                                 offset_uas=p,target_delta=d,median_test_delta=np.median(v),
                                 better=int(sum(v<0))))
    save(out,'stress',rows)
    print(pd.DataFrame(rows).query('omitted_train=="none"').to_string(index=False))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=OUT)
    stress(parser.parse_args().out)
