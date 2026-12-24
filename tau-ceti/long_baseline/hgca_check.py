"""Optional secondary check using an existing HGCA EDR3 CSV export."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from catalog import ROOT,OUT,save


def check(path,out=OUT):
    h=pd.read_csv(path,usecols=['hip_id','gaia_ra','gaia_dec','chisq'])
    a=pd.read_csv(out/'frame_residuals.tsv',sep='\t',dtype={'source_id':str})
    b=pd.read_csv(ROOT/'field.tsv',sep='\t')
    a=a.merge(h,left_on='hip',right_on='hip_id',validate='one_to_one')
    a=a.merge(b[['hip_id','dr3_ra','dr3_dec']],on='hip_id',validate='one_to_one')
    s=3600*np.hypot((a.dr3_ra-a.gaia_ra)*np.cos(np.deg2rad(a.dr3_dec)),a.dr3_dec-a.gaia_dec)
    scores=pd.read_csv(out/'frame_scores.tsv',sep='\t')
    q=scores.query('case=="preferred" and correction=="field_fit" and subset=="matched"').set_index('endpoint')
    # Do not refit the field or use the EDR3 measurement in the DR4 likelihood.
    x=a[(s<5)&(a.chisq<5.991)&a.quality]
    rows=[]
    for group in ['field','matched']:
        k=x[x.subset==group]
        for ep in ['Hip','Gaia']:
            r=np.hypot(k[ep+'_east'],k[ep+'_north'])
            rows.append(dict(sample=group,endpoint=ep,n=len(k),median_amp=np.median(r),
                        median_norm=np.median(k[ep+'_norm']),as_large=sum(r>=q.loc[ep,'target_amp']),
                        as_large_norm=sum(k[ep+'_norm']>=q.loc[ep,'target_norm'])))
    save(out,'hgca_subset',rows)
    return pd.DataFrame(rows)

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('hgca_file',type=Path)
    p.add_argument('--out',type=Path,default=OUT)
    args=p.parse_args()
    print(check(args.hgca_file,args.out))
