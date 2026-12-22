"""Check rapid image-centroid motion using AF1-6 vs short-arc prediction.

Run after stellar_epoch.py. The slope is diagnostic only; later windows can
lose the moving object. This is not an independent ephemeris fit.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def evaluate(data, r):
    sid = int(r['star'])
    star = data[data.star == sid]
    dt = star.tcb_s - float(r['t0'])*86400.
    ids = star.loc[abs(dt) <= 60, 'transit'].unique()
    out = dict(number_mp=r.get('number_mp'), star=sid, n_transit=len(ids))
    if len(ids) != 1:
        return out
    use = star[(star.transit == ids[0]) & (star.af <= 6) & (star.gate == 0)
               & ((star.ipd & 15) == 0) & (star.al_err > 0)].dropna(
        subset=['tcb_s', 'al_mas', 'al_err'])
    out.update(transit=str(ids[0]), n_al=len(use))
    if len(use) < 4:
        return out
    t = use.tcb_s - float(r['t0'])*86400.
    m, b = np.polyfit(t, use.al_mas, 1, w=1/use.al_err)
    angle = np.deg2rad(float(r['position_angle_scan']))
    expect = float(r['vx'])*np.sin(angle) + float(r['vy'])*np.cos(angle)
    out.update(slope_mas_s=m, projected_sso_mas_s=expect,
               scatter_mas=np.std(use.al_mas-m*t-b))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--targets', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    tab = pd.read_csv(args.out/'stellar_ccd.csv')
    targets = pd.read_csv(args.targets).to_dict('records')
    results = [evaluate(tab, row) for row in targets]
    pd.DataFrame(results).to_csv(args.out/'scan_check.csv', index=False)
