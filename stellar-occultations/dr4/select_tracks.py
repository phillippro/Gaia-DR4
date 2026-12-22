"""Fixed selection on real positions and displaced-track controls. No photometric cuts."""
import pandas as pd
import numpy as np
from pathlib import Path
from geometry import pairs
SHIFTS=(0,-1500,1500)
def classify(s):
    s=s.copy()
    s['support']=s.speed*np.maximum(abs(s.tmin-2.21),abs(s.tmax+2.21))
    # reserve 300 mas for epoch propagation. Mark exceptions in audit.
    s['complete_cone']=(s.support+max(SHIFTS)+20+300<5000)
    frames=[]
    for delta in SHIFTS:
        dist=np.hypot(s.b-delta,(s.tc-s.t_edge)*s.speed)
        k=(dist<=20)
        d=s.loc[k].copy()
        d['shift_mas']=delta
        d['miss_mas']=dist[k]
        frames.append(d)
    return pd.concat(frames,ignore_index=True)
def collect(directory='tracks',cache='stage'):
    root=Path(directory); out=Path(cache);out.mkdir(exist_ok=True)
    frames=[]; alln=[]
    for path in sorted(root.glob('tracks*.parquet')):
        fs=sorted(root.glob(path.stem.replace('tracks','pairs')+'_*.csv'))
        if not fs: continue
        a=pd.read_parquet(path)
        for f in fs:
            j,count=map(int,f.stem.split('_')[-1].split('of'))
            idx=np.array_split(np.arange(len(a)),count)[j]
            assert len(idx)>0
            dest=out/(f.stem+'.parquet')
            if not dest.exists():
                s=pairs(a,[f])
                assert s.idx.isin(idx).all()
                s['file']=path.stem
                s.to_parquet(dest)
            else:s=pd.read_parquet(dest)
            c=classify(s)
            alln.append([f.stem,len(idx),len(s),s.transit_id.nunique(),s.pm_ok.sum(),(s.near<=100).sum(),(s.near<=50).sum()])
            frames.append(c)
    r=pd.concat(frames,ignore_index=True).sort_values(['shift_mas','miss_mas'])
    pd.DataFrame(alln,columns=['batch','queried','pairs','with_star','pm_known','within100','within50']).to_csv('counts.csv',index=False)
    r.to_csv('selection.csv',index=False)
    return r
if __name__=='__main__':
    r=collect()
    print(r.groupby(['shift_mas','pm_ok']).size())
    print(r.loc[r.shift_mas==0,['number_mp','star','epoch','g_mag','mag','b','near','tc','speed','pm_ok','ruwe','star_sigma_mas']].round(3).to_string(index=False))
