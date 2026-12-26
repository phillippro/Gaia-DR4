"""Tests of the first-epoch error model and additive DR4 coefficient offsets."""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.linalg import block_diag
from paper1_xp import EARLY, OUT, base_ids, projected_host, profile
from paper1_models import GRID,physical_grid
from paper1_response import RESPONSE


def run(out=OUT):
    from gaiaxpy.input_reader.input_correction import prepare_corrections, correct_coefficients, anti_correct_coefficients
    corr=prepare_corrections()
    with np.load(GRID) as grid, np.load(RESPONSE) as response:
        r,g=dict(response),physical_grid(grid)
    ids=base_ids(r)
    t=np.geomspace(4000.,1e6,1601)
    y,curves,cov,shifts,scatter=[],[],[],[],[]
    for b in ('bp','rp'):
        df,M,C=projected_host(r,b,ids,EARLY)
        y.append(df.difference.to_numpy())
        cov.append(C)
        scatter.append(np.full_like(C,df.sky_sigma.iloc[0]**2))
        c=CubicSpline(np.log(g['temp']),g[b][0],axis=0)(np.log(t))
        curves.append(c@M.T)
        # Relative to the working linear difference, estimate the change of
        # the additive catalogue term from the host to host + transient.
        k=b+'_'
        ok=np.isin(r[k+'id'],ids)[:,None]&r[k+'use']
        h=np.linalg.lstsq(r[k+'matrix'][ok]/r[k+'err'][ok,None],
                          r[k+'flux'][ok]/r[k+'err'][ok],rcond=.06)[0]
        hphys=correct_coefficients(h,corr[b],b)
        total=hphys+c*11.1
        sim=np.stack([anti_correct_coefficients(x,corr[b],b) for x in total])
        shifts.append((sim-h-11.1*c)@M.T)
    y=np.concatenate(y)
    curves=np.hstack(curves)
    C=block_diag(*cov)
    sky=block_diag(*scatter)
    results=[]
    for label,cc,m in [('standard',C,curves),('double_sky_sd',C+3*sky,curves),
                       ('no_sky_term',C-sky,curves),('catalogue_offset',C,curves+np.hstack(shifts)/11.1)]:
        row,*_=profile(y,m,cc,t)
        results.append(dict(case=label,**row))
    pd.DataFrame(results).to_csv(out/'xp_sensitivity.csv',index=False)


if __name__=='__main__':
    run()
