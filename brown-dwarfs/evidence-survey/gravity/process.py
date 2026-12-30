"""Scratch-restricted pipeline. Prefer a single process, and archive one exposure
before moving on. Optional cleanup only removes checked scratch files made here.
"""
from run_recipe import reduction
from compact import *
from cache import retire
def one(hd,ix,cleanup):
    row=next(r for r in rows(recipe(hd,'associations')) if r['hd']==hd and int(r['ix'])==ix)
    key=row['raw']
    print('begin',hd,ix,key,flush=True)
    reduction(hd,ix)
    compact(hd,ix)
    if cleanup:retire(hd,[key],False)
    print('done',hd,ix,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('hd',choices=['206','4747','cd','206c','gl']);p.add_argument('indices',type=int,nargs='+')
    p.add_argument('--clean-scratch',action='store_true')
    a=p.parse_args()
    for i in a.indices:one(a.hd,i,a.clean_scratch)

