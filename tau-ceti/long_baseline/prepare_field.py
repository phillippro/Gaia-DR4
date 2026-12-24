"""Build the fixed DR3 selection using the local Hipparcos crossmatch and HGCA RVs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent

def select(crossmatch,hgca,validation=ROOT.parent/'validation'):
    use=['hip_id','dr3_source_id','Gmag_dr3','dr3_ra','dr3_dec']
    a=pd.read_csv(crossmatch,sep='|',usecols=use,dtype={'dr3_source_id':str})
    a=a.dropna(subset=['hip_id']).drop_duplicates(['hip_id','dr3_source_id'])
    a=a[a.Gmag_dr3.between(2.8,4.8)]
    a=a[~(a.duplicated('hip_id',False)|a.duplicated('dr3_source_id',False))].sort_values('hip_id')
    b=pd.read_csv(validation/'results/bright/roster.tsv',sep='\t',dtype={'source_id':str})
    matched=set(b[b.status=='included'].source_id)
    old=set(pd.read_csv(validation/'results/controls.tsv',sep='\t',dtype=str).source_id)
    a['subset']=np.select([a.hip_id==8102,a.dr3_source_id.isin(matched),a.dr3_source_id.isin(old)],
                           ['target','matched','pilot'],default='field')
    # The local HGCA export lost source identifier precision. Use only Hipparcos IDs
    # and verify sky positions, never join on the Gaia identifier in this file.
    rv=pd.read_csv(hgca,usecols=['hip_id','gaia_ra','gaia_dec','radial_velocity','radial_velocity_error'])
    x=a.merge(rv,on='hip_id',how='left',validate='one_to_one')
    dist=3600*np.hypot((x.dr3_ra-x.gaia_ra)*np.cos(np.deg2rad(x.dr3_dec)),x.dr3_dec-x.gaia_dec)
    ok=(dist<5)&(abs(x.radial_velocity)<500)&(x.radial_velocity_error<100)
    x['rv_hgca']=x.radial_velocity.where(ok)
    x['erv_hgca']=x.radial_velocity_error.where(ok)
    return x[use+['subset','rv_hgca','erv_hgca']]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('crossmatch',type=Path)
    p.add_argument('hgca',type=Path)
    p.add_argument('--out',type=Path,default=ROOT/'field.tsv')
    arg=p.parse_args()
    a=select(arg.crossmatch,arg.hgca)
    print(a.groupby('subset').rv_hgca.agg(['size','count']))
    a.to_csv(arg.out,sep='\t',index=False,mode='x')
