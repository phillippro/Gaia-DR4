"""Replay existing trial draws and tabulate source-cohort selection effects.
No new independent injections. Bins are left-closed, right-open.
"""
import numpy as np,pandas as pd
from pathlib import Path
from stellar_epoch import EXP,score
def run(root=Path('results')):
    inputs=pd.read_csv(root/'targets.csv').set_index('star')
    z=pd.read_csv(root/'null3.csv')
    rec=pd.read_csv(root/'recovery.csv')
    with np.load(root/'noise.npz') as a:
        d={k:a[k] for k in a}
    t=d['tcb_s']
    l=np.nanmin(t,axis=1)-EXP/2
    h=np.nanmax(t,axis=1)+EXP/2
    assert np.array_equal(z.star,d['star'][:,0]) and np.array_equal(z.transit,d['transit'][:,0])
    s=inputs.loc[z.star]
    g=s.mag.to_numpy()
    strata={'all':np.ones(len(s),bool),'A':s.route.to_numpy()=='A',
            'B':s.route.to_numpy()=='B','control':s.route.to_numpy()=='control',
            'G<18':g<18,'18-19':(g>=18)&(g<19),'19-20':(g>=19)&(g<20),'G>=20':g>=20}
    rng=np.random.default_rng(20261222)
    rows=[]
    for dur in rec.duration.unique():
        rng.choice([-1,1],len(l))
        n=int(rec.trials.iloc[0])
        idx=rng.integers(0,len(l),n)
        centers=rng.uniform(l[idx],h[idx])
        before=score(d,idx,centers,dur,1.,False)['single_image']
        after=score(d,idx,centers,dur,1.,True)['single_image']
        new=after&~before
        assert new.sum()==int(rec.loc[(rec.duration==dur)&(rec.ratio==1),'single_image_new'].iloc[0])
        for cohort,k in strata.items():
            mask=k[idx]
            ids,j=np.unique(d['star'][idx[mask],0],return_inverse=True)
            total=np.bincount(j)
            yes=np.bincount(j,weights=new[mask].astype(int))
            if not len(ids):continue
            weights=np.random.default_rng(778).multinomial(len(ids),np.ones(len(ids))/len(ids),2000)
            interval=np.quantile((weights@yes)/(weights@total),[.025,.975]) if len(ids)>1 else [np.nan]*2
            rows.append(dict(cohort=cohort,duration=dur,stars=len(ids),transits=int(k.sum()),draws=mask.sum(),
                        recovered=new[mask].sum(),efficiency=new[mask].mean(),
                        star_q025=interval[0],star_q975=interval[1],
                        null3_hits=z.single_image[k&z.effective].sum(),null3_effective=(k&z.effective).sum()))
    df=pd.DataFrame(rows)
    df.to_csv(root/'strata.csv',index=False)
    print(df[df.duration==3].to_string(index=False))
if __name__=='__main__':run()
