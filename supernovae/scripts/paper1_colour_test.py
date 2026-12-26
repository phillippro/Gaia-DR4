"""Compare the common XP model against free normalisations and Dong's independent SED."""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from paper1_xp import EARLY, POST, OUT, base_ids, profile, projected_host
from paper1_models import GRID,physical_grid
from paper1_response import RESPONSE


def run(out=OUT):
    with np.load(GRID) as grid,np.load(RESPONSE) as raw:
        r,g=dict(raw),physical_grid(grid)
    ids=base_ids(r)
    dong=10**4.28
    T=np.unique(np.r_[np.geomspace(4000,1.e6,1601),dong])
    rows=[]
    for name,tid in [('early',EARLY),('post',POST)]:
        arm={}
        for b in ('bp','rp'):
            df,M,C=projected_host(r,b,ids,tid)
            X=CubicSpline(np.log(g['temp']),g[b][0]@M.T,axis=0)(np.log(T))
            y=df.difference.to_numpy()
            inv=np.linalg.inv(C)
            k=np.sum((X@inv)*X,axis=1)
            z=X@(inv@y)
            a=z/k
            arm[b]=(k,z,a,y@inv@y)
        for scale in (1.,.8,1.2,None):
            kb,zb,ab,qb=arm['bp']
            kr,zr,ar,qr=arm['rp']
            if scale is None:
                chi=qb+qr-ab*zb-ar*zr
            else:
                chi=qb+qr-(scale*zb+zr)**2/(scale**2*kb+kr)
            j=chi.argmin()
            delta=chi-chi[j]
            ok=delta<3.84146
            at=np.where(T==dong)[0][0]
            rows.append(dict(epoch=name,bp_factor='free' if scale is None else str(scale),
                             T_grid_K=T[j],low95=T[ok].min() if not ok[0] else np.nan,
                             high95=T[ok].max() if not ok[-1] else np.nan,chi2=chi[j],
                             delta_at_19055=delta[at],bp_rp_norm_at_19055=ab[at]/ar[at]))
    pd.DataFrame(rows).to_csv(out/'xp_colour_test.csv',index=False)


if __name__=='__main__':
    run()
