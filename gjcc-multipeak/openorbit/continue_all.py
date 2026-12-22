"""Parallel run of all remaining OpenOrbit v2.4 trials; no solver changes.
Examples: python openorbit/continue_all.py --jobs 8
"""
import os,sys,json,hashlib,csv,time,argparse,multiprocessing as mp
from pathlib import Path
import full_array as A
import run
def task(ix):
    start=time.monotonic()
    A.work(ix,None)
    return ix,round(time.monotonic()-start,1)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=8)
    a=p.parse_args()
    A.checklayout()
    print('public gaiamock',run.gaiamock.__version__,'jobs',a.jobs,flush=True)
    order=[j*4+k for k in range(4) for j in range(64)]
    with mp.get_context('fork').Pool(a.jobs) as pool:
        for n,(ix,t) in enumerate(pool.imap_unordered(task,order),1):
            print('finished',n,'/256',ix,t,time.strftime('%FT%T'),flush=True)
    A.merge()
