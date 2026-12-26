"""Print canonical ESA requests for the unchanged cohort. No scoring or archive calls."""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'annual'))
from select_next import check,epoch_url,catalog_url

def requests(folder):
    sources=check()
    cat=folder/'sources.csv'
    yield cat.name,catalog_url(sources.source_id)
    info=pd.read_csv(cat,dtype={'source_id':str})
    assert len(info)>0 and set(info.source_id)<=set(sources.source_id)
    a=sources.merge(info,on='source_id',how='left',validate='one_to_one',indicator=True)
    t=(a.ref_epoch-2016.)*.001
    dra=(a.ra-a.dr3_ra+180)%360.-180.
    d=np.hypot(3600*np.cos(np.deg2rad(a.dr3_dec))*dra-t*a.dr3_pmra,
               3600*(a.dec-a.dr3_dec)-t*a.dr3_pmdec)
    blue=a.bp_rp.between(.245,.545,inclusive='left')
    red=a.bp_rp.between(1.545,1.845,inclusive='right')
    same=((a.side=='blue')&blue)|((a.side=='red')&red)
    ids=a.loc[(a._merge=='both') & (d<=1.) & a.phot_g_mean_mag.between(2.81,3.81) & same,'source_id'].tolist()
    for j in range(0,len(ids),8):
        yield f'packet_{j:02d}.raw',epoch_url(ids[j:j+8])

if __name__=='__main__':
    print(json.dumps(dict(requests(ROOT/'observation/cache'))))
