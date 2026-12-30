"""Compact representation of the companion's usable 1D Gaia samples."""
from pathlib import Path
from select_list import *
import numpy as np
N=P/'windows'
def run():
    a=rd(N/'strips.csv')
    v={(r['key'],r['transit_id']):r for r in rd(N/'visits.csv')if r['body']=='B'}
    z={};h=[]
    for t in rd(P/'targets.csv'):
        k=t['key']
        good=[r for r in a if r['key']==k and r['body']=='B'and r.get('length')=='12'
            and r['flag']=='0' and r.get('imflag')=='0' and r.get('photflag')
            and not int(r['photflag'])&511 and float(r.get('sflux')or 0)>0. and 2<=int(r['j'])<=9]
        ids=np.unique([int(x['transit_id'])for x in good])
        z[k+'_index']=np.array([[int(x['transit_id']),int(x['j'])]for x in good],dtype=np.int64)
        z[k+'_samples']=np.array([[float(x['s'+str(n)])for n in range(12)]for x in good])
        z[k+'_config']=np.array([[float(x[n])for n in ['pixel','width','u','v','time']]+
                         [float(v[k,x['transit_id']][n])for n in ['row','fov','shear','day']]for x in good])
        h.append(dict(key=k,visits=len(ids),N=len(good)))
    assert sum(v['N']for v in h)>14900
    save(N/'usable.csv',h)
    np.savez_compressed(N/'samples.npz',**z)
if __name__=='__main__':run()
