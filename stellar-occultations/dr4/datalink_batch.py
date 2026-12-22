"""Collect three stellar products using a cache, logging partial returns."""
import pandas as pd, sys
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from stellar_epoch import download,PRODUCTS
import time
def get(job):
    t=time.time()
    prod,ids,dest=job
    try:
        download(job)
    except Exception as e:
        print(prod,str(e)[:90],flush=True)
    print(prod,len(ids),sum((dest/f'{s}_{prod}.fits').exists() for s in ids),time.time()-t,flush=True)
if __name__=='__main__':
    target,folder=sys.argv[1:3]
    limit=int(sys.argv[3]) if len(sys.argv)>3 else 4
    dest=Path(folder);dest.mkdir(exist_ok=True)
    ids=pd.read_csv(target).star.drop_duplicates().tolist()
    jobs=[(p,ids[i:i+limit],dest) for i in range(0,len(ids),limit) for p in PRODUCTS]
    with ThreadPoolExecutor(3) as pool:list(pool.map(get,jobs))
