"""Hold out host transits and inject continua into the actual response matrices."""
import numpy as np
import pandas as pd
from scipy.linalg import block_diag, solve_triangular
from scipy.interpolate import CubicSpline
from paper1_xp import EARLY, OUT, projected_host, base_ids, profile
from paper1_response import RESPONSE
from paper1_models import GRID, physical_grid


def test_data(r,g,ids,tid,rc):
    bands=[projected_host(r,b,[i for i in ids if i!=tid],tid,rc) for b in ['bp','rp']]
    y=np.concatenate([a[0].difference for a in bands])
    C=block_diag(*[a[2] for a in bands])
    M=np.hstack([g[b][0]@a[1].T for b,a in zip(['bp','rp'],bands)])
    return y,C,M


def run(out=OUT):
    with np.load(RESPONSE) as raw,np.load(GRID) as grid:
        r,g=dict(raw),physical_grid(grid)
    ids=base_ids(r)
    hold=[]
    for rc in [.02,.06,.15]:
        for tid in ids+[EARLY]:
            y,C,M=test_data(r,g,ids,tid,rc)
            row,*_=profile(y,M,C,g['temp'])
            hold.append(dict(transit_id=tid,early=tid==EARLY,cut=rc,n=len(y),
                             null_chi2=row['chi2']+row['delta_null'],gain=row['delta_null'],
                             F550=row['F550']))
    cv=pd.DataFrame(hold)
    cv.to_csv(out/'host_validation.csv',index=False)
    print(cv[~cv.early].groupby('cut').agg({'null_chi2':['median','mean'],'gain':['median','max']}))
    y,C,M=test_data(r,g,ids,EARLY,.06)
    L=np.linalg.cholesky(C)
    T=np.geomspace(4000.,1e6,601)
    X=solve_triangular(L,CubicSpline(np.log(g['temp']),M)(np.log(T)).T,lower=True).T
    w=np.sum(X**2,axis=1)
    rng=np.random.default_rng(20261226)
    sim=[]
    for truth in [15000,30000,60000,120000]:
        true_x=solve_triangular(L,CubicSpline(np.log(g['temp']),M)(np.log(truth)),lower=True)
        z=12*true_x[:,None]+rng.normal(size=(len(y),1000))
        gains=np.maximum(X@z,0)**2/w[:,None]
        best=gains.max(axis=0)
        true_g=np.maximum(true_x@z,0)**2/(true_x@true_x)
        sim.append(dict(input_K=truth,input_F550=1.2e-18,n=z.shape[1],
                        median_grid_K=np.median(T[gains.argmax(axis=0)]),
                        fraction_unbounded68=np.mean(best-gains[-1]<=1),
                        fraction_cover68=np.mean(best-true_g<=1),
                        fraction_cover95=np.mean(best-true_g<=3.84146)))
    pd.DataFrame(sim).to_csv(out/'injections.csv',index=False)
    print(sim)


if __name__=='__main__':
    run()
