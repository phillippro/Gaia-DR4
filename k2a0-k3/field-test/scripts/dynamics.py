"""A finite-time screen of the actual full-data optima, separate from the prediction test."""
from validate import m, np, CACHE, OUT
from multiprocessing import get_context
import hashlib
import pandas as pd

def work(job):
    file,k,mode,scale=job
    with np.load(CACHE/file) as z:x=z['x']
    model=m.Model(k)
    h=model.h/scale
    flag,elapsed,de,da=model.sim(x,h=h,years=1000.)
    row=dict(filename=file,k=k,mode=mode,step_days=h,flag=flag,elapsed_yr=elapsed,
             max_sampled_dE=de,max_sampled_da=da,fit_sha256=hashlib.sha256(x.tobytes()).hexdigest())
    print(row,flush=True)
    return row

if __name__=='__main__':
    df=pd.read_csv(OUT/'chosen.csv')
    jobs=[(row.filename,row.k,row.mode,scale) for row in df[df.fold==-1].itertuples() for scale in (2,4)]
    with get_context('spawn').Pool(2) as pool:
        pd.DataFrame(pool.map(work,jobs,chunksize=1)).to_csv(OUT/'dynamics.csv',index=False)
