"""Build the input files for Horizons and the displaced sky controls.
Run after select_tracks.py and audit_b.py in the working directory."""
from pathlib import Path
import pandas as pd
import numpy as np
import requests

def make(s,b,root=Path('.')):
    a=s.copy()
    a['route']=np.where(a.shift_mas.eq(0),'A','control')
    # Re-identify provisional designations via SBDB. Keep exact IDs as strings.
    a['original_number']=a.number_mp
    a['transit_id']=a.transit_id.astype(str)
    for sso,des,mp in [(-4276036096,'2010 AK86',831948),(-4276619946,'2003 FL1',848059)]:
        m=a.source_id==sso
        a.loc[m,'designation']=des
        a.loc[m,'number_mp']=mp
    a['source_id']=a.source_id.astype(str)
    b=b.head(4).copy()
    b['route']='B'
    b['transit_id']=b.linked_transit.fillna('')
    b['shift_mas']=0
    b['source_id']=''
    b['miss_mas']=b.near
    x=pd.concat([a,b],ignore_index=True)
    assert not x.star.duplicated().any(), 'For repeated stars join also by epoch'
    for k in ['duration']:
        if k in x:del x[k]
    x.to_csv(root/'targets.csv',index=False)
    x[x.route!='control'].to_csv(root/'predict.csv',index=False)
    return x
if __name__=='__main__':
    make(pd.read_csv('selection.csv',dtype={'transit_id':str,'source_id':str}).astype({'source_id':'int64'}),
         pd.read_csv('b_pairs.csv',dtype={'linked_transit':str}))
