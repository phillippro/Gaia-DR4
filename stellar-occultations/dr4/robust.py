"""Star-cluster resampling of recovery and a diagnostic for broad dimming.
Replays the exact injection positions used by stellar_epoch.calibrate.
The post-hoc off-event filter is not used for the primary rates.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from stellar_epoch import EXP, score
from scipy.stats import binomtest

def checks(root):
    with np.load(root/'noise.npz') as arr:
        d = {k: arr[k] for k in arr}
    t = d['tcb_s']
    l = np.nanmin(t,axis=1)-EXP/2
    h = np.nanmax(t,axis=1)+EXP/2
    stars, groups = np.unique(d['star'][:,0],return_inverse=True)
    n = len(stars)
    weights = np.random.default_rng(778).multinomial(n,np.ones(n)/n,2000)
    r = pd.read_csv(root/'recovery.csv')
    controls = pd.read_csv(root/'controls.csv')
    rng = np.random.default_rng(20261222)
    rows = []
    for dur in r.duration.unique():
        z = controls[controls.duration==dur].reset_index(drop=True)
        time = (l+h)/2 + rng.choice([-1,1],len(l))*12.
        assert np.allclose(z.displaced_tcb_s,time,atol=1e-5,rtol=0)
        count = int(r.trials.iloc[0])
        idx = rng.integers(0,len(l),count)
        tc = rng.uniform(l[idx],h[idx])
        if dur==3:
            valid = d['usable'] & (np.abs(t-time[:,None])<(dur+EXP)/2)
            off = d['usable'] & ~valid
            good = np.sum(off,axis=1)>=3
            for val, base in [('flux','base'),('image_rate','im_base')]:
                with np.errstate(invalid='ignore',divide='ignore'):
                    ratio = np.where(off,d[val]/d[base],np.nan)
                z[val+'_outside'] = np.nanmedian(ratio,axis=1)
                good &= (np.abs(z[val+'_outside']-1)<.05).to_numpy()
            z['effective'] = valid.any(axis=1)
            z['two_effective'] = (valid[:,1:] & valid[:,:-1]).any(axis=1)
            z['stable_outside'] = good
            z.to_csv(root/'null3.csv',index=False)
        f=1.
        pre = score(d,idx,tc,dur,f,False)['single_image']
        post = score(d,idx,tc,dur,f,True)['single_image']
        rec = post & ~pre
        assert rec.sum()==int(r.loc[(r.duration==dur)&(r.ratio==f),'single_image_new'].iloc[0])
        denom = np.bincount(groups[idx],minlength=n)
        hits = np.bincount(groups[idx],weights=rec.astype(float),minlength=n)
        if n<2: raise ValueError('Star bootstrap requires at least two distinct sources')
        lo,hi = np.quantile((weights@hits)/(weights@denom),[.025,.975])
        jack = (hits.sum()-hits)/(denom.sum()-denom)
        rows.append(dict(duration=dur,ratio=f,rate=rec.mean(),cluster_low=lo,cluster_high=hi,
                         jack_min=jack.min(),jack_max=jack.max(),stars=n,draws=count))
    pd.DataFrame(rows).to_csv(root/'sensitivity.csv',index=False)

if __name__=='__main__':
    checks(Path('results'))
