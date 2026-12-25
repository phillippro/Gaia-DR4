"""An a^8 diagnostic for post-entry orbital decay in the pinned tidal model."""
import argparse
from pathlib import Path
import math
import numpy as np
import pandas as pd
from analyse import RESULTS, read_table, save
from continuation import split_tables

YEAR_SECONDS=365.25*86400.
K2=0.03


def circular_coefficient(G,M,m,R,tau):
    """AU^8 / yr for the circular, unsynchronized host term. See decay.md."""
    return 96.*K2*tau*G*(M+m)*(m/M)*R**5


def check(x,anchor,lag_factor=1.):
    """Measure the first 100 kyr with a verified start. Never infer a new endpoint."""
    x=x.sort_values('yr',kind='stable').drop_duplicates('yr',keep='last').reset_index(drop=True)
    z=x.iloc[0]
    top=np.fromstring(anchor.read_text(),sep=' ')
    j,n,yr,G,n0,eps,qp,hj,gr,inside=top[:10]
    assert j==z.j and inside==1 and abs(hj-z.t_HJ)<1.e-6 and yr==z.yr
    M,R,m=top[10],top[11],top[18]
    assert math.isfinite(lag_factor) and lag_factor>0.
    tau=.5/n0/1.e7*lag_factor
    mu=G*(M+m)
    C=circular_coefficient(G,M,m,R,tau)
    result=dict(group=z.group,j=int(j),resolution=z.resolution,t_HJ=hj,tau_A_s=tau*YEAR_SECONDS,
                coefficient=C,sampled=0,complete=0)
    # Evaluate the split series only. Do not splice data across an IAS15 guard.
    x=x[x.yr>=hj+10000.-1.e-6].copy()
    if len(x)<2 or abs(x.yr.iloc[0]-hj-10000.)>1.e-5: return result
    stop=np.searchsorted(x.yr.values,x.yr.iloc[0]+100_000.)
    x=x.iloc[:stop+1]
    t=x.yr.to_numpy()
    assert np.all(np.diff(t)>0)
    a=x.a.to_numpy()
    mean=np.sqrt(mu/a**3)
    slow=1.-x.wA.to_numpy()*np.cos(np.deg2rad(x.psi.to_numpy()))/mean
    # Trapezoidal quadrature on the retained physical years, including any uneven gaps.
    host=C*sum(np.diff(t)*(slow[1:]+slow[:-1])*.5)
    observed=a[0]**8-a[-1]**8
    ratios=x.wb.to_numpy()/mean
    assert math.isfinite(observed+host)
    result.update(sampled=len(x),complete=int(t[-1]-t[0]>=100000.-1.e-6),
                  start_yr=t[0],end_yr=t[-1],interval_yr=t[-1]-t[0],max_gap_yr=max(np.diff(t)),
                  start_a=a[0],end_a=a[-1],max_sampled_e=x.e.max(),
                  max_planet_spin_mismatch=max(abs(ratios-1)),max_planet_spin_tilt_deg=x.spin_b.max(),
                  projected_host_factor_min=min(slow),projected_host_factor_max=max(slow),
                  measured_a8_drop=observed,circular_host_a8_drop=host,
                  ratio=observed/host if host else np.nan)
    return result


def run(folder=RESULTS):
    split=split_tables(folder)
    first=split[split.segment=='check'].copy()
    overlap=read_table(folder/'overlap.tsv').set_index(['group','j','resolution'])
    result=[]
    for (g,j,n),x in first.groupby(['group','j','resolution']):
        row=check(x,folder/'anchors'/f'{g}_{j:03d}_check.txt')
        row['overlap_passed']=int((g,j,n) in overlap.index and overlap.loc[(g,j,n),'passes']==1)
        result.append(row)
    d=pd.DataFrame(result)
    save(d,folder/'decay_check.tsv')
    eligible=d[(d.overlap_passed==1)&(d.complete==1)&(d.max_sampled_e<=.001)]
    if len(eligible):
        print('Circular comparison',len(eligible),'of',len(d),'resolution runs')
        print('Measured / stellar term',eligible.ratio.min(),eligible.ratio.max())
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    run(p.parse_args().folder)
