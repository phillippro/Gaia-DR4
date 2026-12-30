"""Window geometry cut for absolute astrometry.

ESA warns that some sample_pos_al values are grossly discrepant. Use
only the commanded window origins, sizes and shear. A source cannot
move by hundreds of mas from AF2 to AF9 in one ordinary transit. Keep
the full set for analyses with a separate arbitrary centre on each CCD.
"""
import numpy as np
def consistent(q,limit=600.):
    center=q.ref+.5*(q.y.shape[1]-1.)*q.width
    high=np.full(q.n,-np.inf);low=np.full(q.n,np.inf)
    good=q.flag==0
    np.maximum.at(high,q.i[good],center[good])
    np.minimum.at(low,q.i[good],center[good])
    return (high-low<=limit)[q.i]
def inventory():
    from pair_shape import get,WIN,save
    rows=[];case=[]
    for path in sorted(WIN.glob('[aw]??_images.csv')):
        k=path.name[:3]
        q=get(k)
        pick=q.flag==0
        m=consistent(q)
        assert np.array_equal(consistent(q,400.),m) and np.array_equal(consistent(q,1000.),m)
        ctr=q.ref+.5*(q.y.shape[1]-1.)*q.width
        for i,tid in enumerate(q.ids):
            p=pick&(q.i==i)
            if not p.any():continue
            a=np.flatnonzero(p)[0]
            rows.append(dict(key=k,ordinal=int(q.ordinal[a]),tid=int(tid),tier=int(q.level[a]),
                accepted=int(m[a]),n=sum(p),t=q.t[a],span=np.ptp(ctr[p]),length=q.y.shape[1]))
        kept=pick&m
        drop=pick&~m
        r=dict(key=k,raw=len(np.unique(q.ids[q.i[pick]])),clean=len(np.unique(q.ids[q.i[kept]])),
         ccd=sum(pick),nccd=sum(kept),affected=sum(drop&(q.level>=2)),discard=sum(drop))
        print(r,flush=True);case.append(r)
    save(WIN/'geometry_visits.csv',rows)
    save(WIN/'geometry_selection.csv',case)
if __name__=='__main__':inventory()

