"""Reconstruct a missing scan angle from nearby transit times.

Use differences of the reference-line times encoded in the Gaia
transit identifiers. Validate against the withheld astrometric CCD
angles of the target on the other visits. There is no velocity input.
"""
from select_list import P,rd,save
import numpy as np
def axis(r):
    a,d=np.radians([float(r[k])for k in ('ra','dec')])
    x,y=np.cos(a),np.sin(a);z,w=np.sin(d),np.cos(d)
    return np.array([[-y,x,0.],[-x*z,-y*z,w],[x*w,y*w,z]])
def angles(key):
    path=P/'data/surveys'/f'{key}field.csv'
    q=rd(path)
    t=rd(P/'data/surveys'/f'{key}prv.csv')
    src=next(r for r in rd(P/'targets.csv')if r['key']==key)
    rg=rd(P/'data/gaia.csv')
    ref=next(r for r in rg if r['source_id']==src['a_id'])
    A=axis(ref)
    gg=P/'data/field'
    if key=='w33':gg=gg/'deep'
    cat={r['source_id']:r for r in rd(gg/(key+'_ref.csv'))}
    assert {r['source_id']for r in q}.isdisjoint([src['a_id'],src['b_id']])
    fields={r['source_id'] for r in q}
    rows={}
    def time(r):return int(r['transit_id'])>>17
    def mu(r):
        b=axis(r)
        return float(r['pmra'])*b[0]+float(r['pmdec'])*b[1]
    for r in t:
        epoch=float(r['obs_time_rv'])/365.25-7.5
        rows0=[]
        for sid in sorted(fields):
            h=cat[sid]
            g=min((u for u in q if u['source_id']==sid),key=lambda u:abs(time(u)-time(r)))
            dt=(time(g)-time(r))*2.3703704e-9*86400.
            if abs(dt)>8.:continue
            offset=((axis(h)[2]-A[2])*(180.*3600000./np.pi)+(mu(h)-mu(ref))*epoch)@A[:2].T
            rows0.append([*offset/60000.,dt])
        if len(rows0)<3:continue
        m=np.array(rows0);X=m[:,:2];y=m[:,2]
        b=np.linalg.lstsq(X,y,rcond=None)[0]
        norm=np.linalg.norm(b)
        if norm<=0.:continue
        U=b/norm
        rms=np.std(y-X@b)
        rows[r['transit_id']]=dict(key=key,tid=r['transit_id'],n=len(y),norm=norm,rms=rms,cond=np.linalg.cond(X),
                                     U=U[0],V=U[1],diff=np.nan)
    return rows
def compare(rows,d):
    for r in d:
        a=rows.get(r['tid'])
        if a is None or not r['frame']:continue
        v=np.array([float(r[k]) for k in ('U','V')])
        if np.isfinite(v).all():
            a['diff']=np.linalg.norm(v-np.array([a['U'],a['V']]))
    return rows
if __name__=='__main__':
    for k in ('w33','w30'):
        if not (P/'data/surveys'/f'{k}field.csv').exists():continue
        x=angles(k)
        path=P/'rvs_control'/f'{k}_epochs.csv'
        if path.exists():
            d=rd(path);compare(x,d)
            for lab in ('norm','diff','rms','cond'):
                print(k,len(x),lab,np.nanpercentile([r[lab]for r in x.values()],[0,10,50,90,100]))
            for u in d:
                if not u['frame']:print(x.get(u['tid']))
        else:
            print([x.get(i)for i in ('25379181877683041','50780316357158502')])
