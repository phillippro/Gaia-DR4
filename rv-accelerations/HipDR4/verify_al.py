"""Independent check of fast XML parsing using Astropy on AIP Data Delivery input."""
import io,sys
import numpy as np,pandas as pd
from astropy.table import Table
import gaiamock.dr4 as dr4
from pathlib import Path
name=sys.argv[1] if len(sys.argv)>1 else 'a000'
a=Path('astro/'+name+'.vot').read_bytes()
t=Table.read(io.BytesIO(a.replace(b'None',b'?')),format='votable',use_names_over_ids=True)
d=pd.read_parquet('al/'+name+'.parquet')
p=pd.read_csv('phot/stars.csv',index_col=0)
err=[]
for i in np.unique(t['source_id']):
 x=t[t['source_id']==i]
 ep=dr4.reduce_epoch_astrometry(x,gate4=p.loc[i,'phot_g_mean_mag']<6)
 g=d[d.source_id==i].sort_values(['t','transit_id'])
 assert np.all(ep['transit_id']==g.transit_id.to_numpy())
 err.append([np.max(abs(ep[k]-g[j].to_numpy())) for k,j in zip(['t_ast_yr','psi','plx_factor','ast_obs','ast_err'],['t','psi','pf','y','formal'])])
print(name,len(err),len(d),np.max(err,axis=0))
