"""Smoke checks on the archived numerical products. Does not require network access."""
from pathlib import Path
import pandas as pd
import numpy as np

def read(stem):
    return pd.read_csv(Path(__file__).resolve().parent/(stem+'.csv'))

def main():
    stars=read('sed_summary')
    assert len(stars)==6
    assert np.max(np.abs(stars.TESS_Jy/stars.XP_TESS_total_Jy-1))<.04
    obs=read('63082902_galex_match')
    matches=obs[obs.sep_arcsec<2]
    assert len(matches)==5 and matches.mjd.nunique()==5
    assert ((matches.fuv_artifact==0)&(matches.nuv_artifact==0)).sum()==3
    curves=read('63082902_gravity')
    assert np.max(curves.max_frac_misfit)<1e-5
    assert curves.loc[curves.pair=='FUV+TESS','NUV_missing_uJy'].min()>80
    assert curves.loc[curves.pair=='FUV+NUV','tess_ppm'].min()>8000
    model=read('52869343_occultation')
    q=model[(model.atmo=='H')&(model['mode']=='fixed')&(model.mass==1.25)&(model.ebv==.09843)]
    assert len(q)==2 and q.T_lim.between(27900,28300).all()
    assert read('rvs_secondary').amplitude_over_error.abs().max()<1
    assert len(read('63082902_lamost'))==2
    print('Checks passed')
if __name__=='__main__':main()
