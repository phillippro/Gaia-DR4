"""Public ESA products for the exact DR4 targets. No private tokens."""
import argparse, csv, io, zipfile, time
import requests,pandas as pd
from pathlib import Path
def get(targets,dest,product):
    dest.mkdir(parents=True,exist_ok=True)
    ids=','.join(map(str,targets))
    if product in ('epoch','xp'):
        table={'epoch':'EPOCH_ASTROMETRY','xp':'MEAN_SPECTRUM_XP'}[product]
        url='https://gea.esac.esa.int/data-server/data'
        p=dict(RETRIEVAL_TYPE=table,ID=ids,RELEASE='Gaia DR4',FORMAT='CSV',DATA_STRUCTURE='DATAMODEL_GAIA',VERBOSE='true')
    else:
        table={'gaia':'gaia_source','dr3':'dr3_neighbourhood','acc':'nss_acceleration_astro'}[product]
        url='https://gea.esac.esa.int/tap-server/tap/sync'
        p=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f'SELECT * FROM gaiadr4.{table} WHERE source_id IN ({ids})',MAXREC=10000)
    r=requests.get(url,params=p,timeout=160)
    r.raise_for_status();data=r.content
    if data.startswith(b'PK'):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            raw=[z.read(k) for k in z.namelist() if k.lower().endswith('.csv')]
    else:raw=[data]
    if not raw:raise RuntimeError('Empty response')
    x=pd.concat([pd.read_csv(io.BytesIO(b),dtype={'source_id':str,'transit_id':str,'dr3_source_id':str}) for b in raw])
    if set(x.source_id)-set(map(str,targets)):raise ValueError('unexpected source')
    for sid,one in x.groupby('source_id'):
        if product=='epoch' and ('centroid_pos_al' not in one or one.transit_id.duplicated().any()):raise ValueError('check epoch schema')
        tmp=dest/f'{sid}.part'
        one.to_csv(tmp,index=False);tmp.replace(dest/f'{sid}.csv')
    print(product,len(x),x.source_id.nunique(),'of',len(targets),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('product',choices=['epoch','gaia','xp','dr3','acc'])
    a.add_argument('--root',type=Path,default=Path('observ'))
    a.add_argument('--batch',type=int,default=46)
    args=a.parse_args()
    d=pd.read_csv(Path(__file__).parent/'data/wd_parent.csv',dtype={'source_id':str})
    dest=args.root/args.product
    ids=[x for x in d[d.nss.isin(['no_astrometry','acc_only'])].source_id if not (dest/f'{x}.csv').exists()]
    for k in range(0,len(ids),args.batch):
        get(ids[k:k+args.batch],dest,args.product)
        time.sleep(1)
