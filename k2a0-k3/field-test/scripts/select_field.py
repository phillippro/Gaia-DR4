"""Freeze control IDs before looking at their epoch residuals."""
from pathlib import Path
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parents[1]/'field'
d=pd.read_csv(p/'matches.raw')
G=10.782082
color=11.713886-9.794787
delta=np.radians(d.dec-28.53227704)
da=np.radians(d.ra-249.46639696)
d['deg']=np.degrees(2*np.arcsin(np.sqrt(np.sin(delta/2)**2+np.cos(np.radians(d.dec))*np.cos(np.radians(28.53227704))*np.sin(da/2)**2)))
d['dg']=d.phot_g_mean_mag-G
d['dc']=d.bp_rp-color
d['distance2']=(d.deg/2)**2+(d.dg/.45)**2+(d.dc/.35)**2
assert not d.source_id.duplicated().any() and 1310908754150989824 not in d.source_id.values
print('Cone, tight',len(d),sum((abs(d.dg)<=.5)&(abs(d.dc)<=.3)))
d=d.sort_values(['distance2','source_id']).head(60)
print(d.describe().loc[['min','50%','max'],['deg','dg','dc','ruwe']])
d.to_csv(p/'selected.csv',index=False)
tight=(d.dg.abs()<=.5)&(d.dc.abs()<=.3)
for j,idx in enumerate([d.source_id[tight].values,*np.array_split(d.source_id[~tight].values,3)]):
 ids=','.join(map(str,idx))
 url='https://gea.esac.esa.int/data-server/data?ID='+ids+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&USE_ZIP_ALWAYS=true'
 (p/f'group{j}.url').write_text(url+'\n')
