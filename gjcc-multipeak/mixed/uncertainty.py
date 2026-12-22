"""Source-paired resampling, holding the fitted detector and the calibration fixed."""
from pathlib import Path
import json,os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
D=Path(__file__).resolve().parent
def evaluate(prefix='pilot_'):
    a=np.load(D/(prefix+'challenge.npz'),allow_pickle=False)
    cuts=json.load((D/'cuts.json').open())
    x,s,y,p=a['X'],a['prob'],a['y'],a['Pinj']
    idx,inv=np.unique(a['source'],return_inverse=True)
    def stats(name,v,period):
        sel=v>=cuts[name];ok=(abs(period/p-1)<.05)&sel
        def grouped(m,c):return np.bincount(inv,weights=c*m)/np.bincount(inv,weights=m)
        return np.stack([grouped((y>=0)&(y<2),sel),grouped(y>=2,sel),grouped(y>=2,ok)],axis=1)
    ml=stats('ML4',s[:,2:].sum(1),np.where(s[:,3]>s[:,2],x[:,17],x[:,16]))
    bl=stats('rescan',x[:,11],x[:,17])
    rs=np.random.default_rng(35678).integers(0,len(idx),(2500,len(idx)))
    delta=ml-bl
    out=dict(templates=len(idx),measures=['fpr','recall','period_recovery'],ML4=ml.mean(0).tolist(),rescan=bl.mean(0).tolist(),difference=delta.mean(0).tolist(),lo_hi=np.quantile(delta[rs].mean(1),[.025,.975],axis=0).tolist())
    print(out,flush=True)
    (D/(prefix+'intervals.json')).write_text(json.dumps(out,indent=2))
if __name__=='__main__':evaluate('' if 'test' in sys.argv else 'pilot_')
