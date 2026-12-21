"""Independent audit of completed batches and fitted curves."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1])
rows=[]
last=-1
for p in sorted(root.glob('b*/done.json')):
    rec=json.loads(p.read_text())
    ids=pd.read_csv(p.parent/'ids.csv').source_id
    assert ids.is_unique and ids.min()>last and ids.max()==rec['last']
    last=rec['last']
    h=pd.read_csv(p.parent/'tracks.csv')
    assert len(h)==rec['usable'] and h.source_id.isin(ids).all()
    assert not h.duplicated(['source_id','transit_id']).any()
    rows.append(rec)
if rows:
    audit=pd.DataFrame(rows)
    audit.to_csv(root/'audit.csv',index=False)
    print(audit.drop(columns='last').sum())
    print('million usable transits:',audit.usable.sum()>=10**6)
if (root/'rank.csv').exists():
    u=pd.read_csv(root/'rank.csv')
    if len(u):
        assert ((u.p_trigger>=0)&(u.p_trigger<=u.p_geom+1e-8)&(u.p_geom<=1)).all()
        print(u.groupby('assumed').p_trigger.agg(['size','sum','max']))
if (root/'fits.csv').exists() and (root/'fits.csv').stat().st_size>2:
    for row in pd.read_csv(root/'fits.csv').itertuples():
        if row.status!='REVIEW':continue
        d=pd.read_csv(root/(row.key+'.csv'))
        fig,ax=plt.subplots(2,1,sharex=True,figsize=(9,6),layout='constrained')
        for axis,col,err,label in zip(ax,['flux','al'],['ef','ea'],['Normalized flux','Local AL (mas)']):
            axis.errorbar(d.t,d[col],yerr=d[err],fmt='ko',label='CCD / formal error')
            for k,c in [('null','#28709a'),('occ','#c54f35')]:
                axis.plot(d.t.to_numpy(),d[col+'_'+k].to_numpy(),'.-',color=c,label=k)
            axis.set_ylabel(label)
            axis.grid(alpha=.18)
        ax[0].legend(ncol=3)
        ax[0].set_title('Review only   '+row.key,fontsize=10)
        ax[1].set_xlabel('Seconds from SSO mean epoch (TCB)')
        fig.savefig(root/(row.key+'.png'),dpi=150)
        plt.close(fig)
