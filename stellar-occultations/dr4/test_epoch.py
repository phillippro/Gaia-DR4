"""Offline regression tests for a known timing grid and a missing CCD."""
import numpy as np
import pandas as pd
from stellar_epoch import EXP, score, baseline, matrix, apertures


def test_recovery():
    n = 7
    rows = []
    for i in range(n):
        for j in range(9):
            rows.append(dict(star=2821795907072,transit=103805904823043230+i,
                             af=j+1,tcb_s=4.86*j + i*200,flux=100. if i else 95.,
                             flux_err=1.,image_rate=100.,valid=True,al_mas=0.,
                             al_err=.5,g_class=3,multi=False,blended=False))
    tab = baseline(pd.DataFrame(rows))
    assert (tab.iloc[:9].base == 100).all()
    m = matrix(tab)
    assert m['transit'][0,0]==103805904823043230
    assert score(m,[1],[200.],1.,0.,True)['single'][0]
    assert not score(m,[1],[200.],1.,3.,True)['single'][0]
    r = score(m,[1],[202.43],3.,1.,True)
    assert all(r[k][0] for k in r)
    assert not score(m,[1],[202.43],3.,1.,False)['pair'][0]
    m['usable'][1,1]=False
    assert not score(m,[1],[202.43],3.,1.,True)['pair'][0]
    # Two-dimensional AF1 samples bin 2 pixels in AC.
    q = dict(ccd_row=4,n_samp_al=np.array([20]+[18]*8+[0]),
             n_samp_ac=np.array([3,6]+[12]*7+[0]),
             af19_samples=np.ones(18*(6+7*12))*EXP,
             background=np.ones(10)*.1,ccd_acq_flags=np.zeros(10,int),
             gates=np.zeros(10,int))
    f = apertures(q)
    assert len(f)==8 and np.isclose(f[1],108-21.6) and np.isclose(f[8],216-21.6)
    q['af19_samples'] = q['af19_samples'][:-1]
    assert not apertures(q)


if __name__ == '__main__':
    test_recovery()
    print('PASS')
