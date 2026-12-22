"""Screen all route-B pairs for room for the finite shadow over the scan window."""
from pathlib import Path
import pandas as pd,numpy as np
from horizons import diameter, MAS, AU
import sys

def screen(table,cache):
    s=table.copy()
    ds={}
    for n in sorted(s.number_mp.unique()):
        d=diameter(int(n),cache)
        ds[n]=d['diameter_km']
        print(n,ds[n],flush=True)
    s['diameter']=s.number_mp.map(ds)
    s['radius']=s.diameter*MAS/(2*AU*s.range_au)
    s['margin']=s.near-s.radius
    return s.sort_values('margin')
if __name__=='__main__':
    cache=Path(sys.argv[1]) if len(sys.argv)>1 else Path('jpl_cache')
    cache.mkdir(exist_ok=True)
    s=screen(pd.read_csv('b_pairs.csv',dtype={'linked_transit':str}),cache)
    print(s[['number_mp','star','near','radius','margin']].head(10).to_string(index=False))
    s.to_csv('b_physical.csv',index=False)
