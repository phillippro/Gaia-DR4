# Run from the survey directory after downloading the SB2 parquet on side 0.
from pathlib import Path
import sys
sys.path.insert(0,str(Path('src').resolve()))
from delivery import job,AIP,read,completed_file
import pandas as pd, numpy as np,io
from reduce import parse
from concurrent.futures import ThreadPoolExecutor
out=Path('deep6')
out.mkdir(exist_ok=True)
ids='1515952176488267008,163233981593016064,6423735473686817664,2907602738096182784,3797206978968367616,1310908754150989824'.split(',')
sel=' WHERE source_id IN ('+','.join(ids)+')'
def astro():
    p=out/'epochs.vot'
    if not p.exists():
        url=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='SELECT source_id FROM gaiadr4.gaia_source'+sel,MAXREC=1000),out/'al.tap')
        key=job(AIP+'uws/data-delivery',dict(job_id=url.split('/')[-1],table_name='epoch_astrometry'),out/'al.delivery')
        completed_file(key+'/results/result',p)
    z=parse(p)
    assert set(z.source_id.astype(str))==set(ids)
    z.to_csv(out/'al.csv',index=False)
    print('AL',z.groupby('source_id').size())
def vel():
    v=pd.read_parquet('raw/sb2.parquet')
    v=v[v.source_id.astype(str).isin(ids)]
    v.to_csv(out/'sb2.csv',index=False)
    cols='source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_assumed_sb2'
    link=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='SELECT '+cols+' FROM gaiadr4.rvs_epoch_parameters_single'+sel,MAXREC=10000),out/'vel.tap')
    blob=read(link+'/results/parquet',timeout=160)
    z=pd.read_parquet(io.BytesIO(blob))
    assert set(z.source_id.astype(str))<=set(ids) and not z.duplicated(['source_id','transit_id']).any()
    print('RV',z.groupby('source_id').size())
    z.to_csv(out/'rv.csv',index=False)
with ThreadPoolExecutor(2) as p:list(p.map(lambda f:f(),[vel,astro]))
