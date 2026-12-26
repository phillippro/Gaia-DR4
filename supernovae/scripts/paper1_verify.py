"""Check saved results, assemble the compact constraints table and verify a replay."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from paper1_inputs import ROOT,CACHE,GROUND,sha


def verify(replay=None):
    out=ROOT/'output'
    def read(name):
        return pd.read_csv(out/(name+'.csv'))
    for rel,meta in json.loads((GROUND/'sources.json').read_text()).items():
        assert sha(CACHE/rel)==meta['sha256'],rel
    audit=read('gaia_audit')
    assert audit.photometry.sum()==audit.spectra.sum()==264
    assert audit.filter(regex='max_abs').max().max()<1.e-7
    obs=read('early_data')
    assert (obs.limit.sum(),len(obs),obs.n.sum())==(6,20,22)
    t=obs.query("band=='G'").mjd.sort_values().to_numpy()
    assert np.isclose(t[1],57144.8876827,rtol=0,atol=.00001)
    assert 5.14<obs.query("band=='V' and not limit").mjd.min()-t[1]<5.16
    fit=read('early_fits').set_index('case')
    assert fit.loc['joint','deviance']<fit.loc['alpha2','deviance']
    assert fit.loc['joint','lo68']<=fit.loc['joint','t0']<=fit.loc['joint','hi68']
    xs=read('xp_fits')
    x=xs.iloc[0]
    assert x.n==117 and x.n_host==11 and x.T_lo95>0 and np.isnan(x.T_hi95)
    assert x.F550_lo68<x.F550<x.F550_hi68
    bp=read('xp_bins')
    with np.load(out/'xp_bin_covariance.npz') as cov:
        for key in ['early','post','control']:
            assert np.all(np.linalg.eigvalsh(cov[key])>0)
            np.testing.assert_allclose(np.sqrt(cov[key].diagonal()),bp[bp.epoch==key].sigma_W_m2_nm)
    cv=read('host_validation').query('cut==0.06')
    assert len(cv)==12 and cv[~cv.early].gain.max()<cv[cv.early].gain.min()
    assert read('injections').n.sum()==4000
    np.testing.assert_allclose(read('xp_colour_test').iloc[0].chi2,x.chi2)
    np.testing.assert_allclose(read('xp_sensitivity').iloc[0].chi2,x.chi2)
    summary=[]
    def record(name,quantity,condition,unit,value,lo,hi):
        summary.append(dict(target=name,quantity=quantity,condition=condition,unit=unit,
                            estimate=value,lower=lo,upper=hi))
    for case in ['joint','curved','omit_early_G','alpha2']:
        a=fit.loc[case]
        record('ASASSN-15lh','t0',case+' profile 68','MJD',a.t0,a.lo68,a.hi68)
        if case!='alpha2':
            record('ASASSN-15lh','alpha',case+' profile 68','dimensionless',a.alpha,a.alpha_lo68,a.alpha_hi68)
    record('ASASSN-15lh','F550','MW corrected continuum profile 68','W m^-2 nm^-1',
           x.F550,x.F550_lo68,x.F550_hi68)
    record('ASASSN-15lh','T_BB','early profile 95 open above','K',np.nan,x.T_lo95,np.nan)
    for _,b in bp.query("epoch=='early'").iterrows():
        f,e=b.F_lambda_W_m2_nm,b.sigma_W_m2_nm
        record('ASASSN-15lh','F_lambda',f'{b.lo_nm}-{b.hi_nm} nm observed +/-1 sigma','W m^-2 nm^-1',f,f-e,f+e)
    for _,a in read('decline').query("window=='matched' and host==0 and band in ['G','V']").iterrows():
        record(a['name'],a.band+' slope','140-680 d no extra host subtraction +/-1 sigma',
               'mag/100d',a.slope,a.slope-a.se,a.slope+a.se)
    pd.DataFrame(summary).to_csv(out/'paper1_constraints.csv',index=False)
    if replay:
        files=sorted(p for p in out.glob('*.csv') if p.stem not in ['paper1_constraints','xp_colour_test'])
        for path in files:
            left,right=pd.read_csv(path),pd.read_csv(replay/path.name)
            if path.stem=='onset_profile':
                np.testing.assert_allclose(left.pop('delta'),right.pop('delta'),rtol=1.e-7,atol=1.e-10)
            if path.stem=='host_validation':
                # Null gains subtract two chi-squares of order 100.
                np.testing.assert_allclose(left.pop('gain'),right.pop('gain'),rtol=1.e-8,atol=1.e-11)
            pd.testing.assert_frame_equal(left,right,check_exact=False,rtol=1.e-7,atol=1.e-28)
        with np.load(out/'xp_bin_covariance.npz') as a,np.load(replay/'xp_bin_covariance.npz') as b:
            for key in a.files:
                np.testing.assert_allclose(a[key],b[key],rtol=1.e-7,atol=1.e-49)
        print('Matched replay tables',len(files),'and all covariance matrices')
    print('Checked source digests, epoch IDs, likelihood profiles, host controls and injections.')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',type=Path)
    verify(p.parse_args().replay)
