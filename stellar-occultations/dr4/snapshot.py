"""Package source and product coverage, keeping catalogue identifiers as strings."""
from pathlib import Path
import json,hashlib,shutil
import argparse
import pandas as pd
import pyarrow.parquet as pq
from stellar_epoch import PRODUCTS

def build(tracks,folder,root):
    batches=[json.loads(f.read_text()) for f in sorted(tracks.glob('tracks*.json'))]
    sources=set()
    for row in batches:
        sources.update(pq.read_table(tracks/row['file'],columns=['source_id'])['source_id'].to_pylist())
    (root/'archive.json').write_text(json.dumps(dict(asteroids=len(sources),files=batches),indent=2)+'\n')
    for k in ('SsoSource.md5','SsoObservation.md5','audit.json'):
        shutil.copyfile(tracks/k,root/k)
    for k in ('counts.csv','targets.csv','external.csv','b_windows.csv','scan.md5'):
        shutil.copyfile(k,root/k)
    tab=pd.read_csv('b_physical.csv',dtype={'linked_transit':str})
    tab.drop(columns=['duration'],errors='ignore').to_csv(root/'b_physical.csv',index=False)
    s=pd.read_csv('sso_b.csv',dtype={'transit_id':str,'source_id':str})
    c=s.groupby(['number_mp','source_id','transit_id']).epoch.agg(['min','mean','max','count']).reset_index()
    c.to_csv(root/'published_b.csv',index=False)
    inputs=pd.read_csv('targets.csv')
    rows=[]
    for r in inputs.itertuples():
        for p in PRODUCTS:
            f=folder/f'{r.star}_{p}.fits'
            rows.append(dict(star=r.star,route=r.route,product=p,exists=f.exists(),
                             size=f.stat().st_size if f.exists() else 0,
                             sha256=hashlib.sha256(f.read_bytes()).hexdigest() if f.exists() else ''))
    pd.DataFrame(rows).to_csv(root/'products.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tracks',type=Path,default=Path('tracks'))
    p.add_argument('--fits',type=Path,default=Path('fits'))
    p.add_argument('--results',type=Path,default=Path('results'))
    args=p.parse_args()
    args.results.mkdir(exist_ok=True,parents=True)
    build(args.tracks,args.fits,args.results)
