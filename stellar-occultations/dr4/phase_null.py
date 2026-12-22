"""No added signals. Integrate over start phases on distinct noise transits.
The independent sample units are not the 128 equally spaced phases."""
from pathlib import Path
import numpy as np,pandas as pd
from stellar_epoch import EXP, score

def run(root=Path('results'),steps=128):
    with np.load(root/'noise.npz') as f:
        d={k:f[k] for k in f}
    l=np.nanmin(d['tcb_s'],axis=1)-EXP/2
    h=np.nanmax(d['tcb_s'],axis=1)+EXP/2
    w=pd.DataFrame(dict(star=d['star'][:,0],transit=d['transit'][:,0]))
    for dur in [0.5,1.,3.,5.,10.]:
        hits={}
        for p in (np.arange(steps)+.5)/steps:
            flags=score(d,np.arange(len(l)),l+(h-l)*p,dur,0.,False)
            for name,flag in flags.items():
                hits[name]=hits.get(name,0)+flag.astype(int)
        for name,v in hits.items():w[f'{name}_{dur:g}s']=v/steps
    w.to_csv(root/'phase_null.csv',index=False)
    print(w.iloc[:,2:].mean())
if __name__=='__main__':run()
