"""Exploratory normal offsets using the same 5-arcsec queries.
This adds a geometry control, not independent photometric exposures."""
from pathlib import Path
import argparse, json, numpy as np, pandas as pd
def run(tracks,stage,out):
    counts=[]
    for path in sorted(tracks.glob('tracks_*.parquet')):
        t=pd.read_parquet(path,columns=['vx','vy','tmin','tmax'])
        length=np.hypot(t.vx,t.vy)*np.maximum(abs(t.tmin-2.21),abs(t.tmax+2.21))
        same=(length+2500+20+300<5000).to_numpy()
        files=sorted(stage.glob(path.stem.replace('tracks','pairs')+'_*.parquet'))
        assert len(files)==3
        g=pd.concat([pd.read_parquet(f,columns=['idx','b','speed','tc','t_edge']) for f in files],ignore_index=True)
        trunc=((g.tc-g.t_edge)*g.speed)**2
        for offset in range(-2500,2501,250):
            sel=(g.b-offset)**2+trunc<=400
            counts.append([offset,len(t),sel.sum(),same.sum(),same[g.idx[sel].to_numpy()].sum()])
    q=pd.DataFrame(counts,columns=['shift_mas','transits','pairs','restricted_transits','restricted_pairs']).groupby('shift_mas').sum()
    assert q.loc[0,'transits']==json.loads((tracks/'audit.json').read_text())['totals']['queries']
    q.to_csv(out)
    print(q)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tracks',type=Path,default=Path('tracks'))
    p.add_argument('--stage',type=Path,default=Path('stage'))
    p.add_argument('--out',type=Path,default=Path('results/shift_grid.csv'))
    a=p.parse_args()
    run(a.tracks,a.stage,a.out)
