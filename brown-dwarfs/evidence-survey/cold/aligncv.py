"""Fresh fits holding out groups of the measured Gaia A rows.
Keep all B, Hipparcos and Doppler observations in the conditioning set.
"""
import align as a
from align import *
source=ll.scans
def split(k,kind):
    d=[r for r in vf.rd(HERE/'input'/f'{k}.csv')if r['mode']=='standard'and r['body']=='A']
    t=np.array([float(r['t'])for r in d])
    assert np.all(np.diff(t)>=0.)
    groups=np.r_[0,np.cumsum(np.diff(t)>1.)]
    if kind=='block':
        b=np.bincount(groups);index=np.minimum(4,(5.*(b.cumsum()-.5*b)/len(d)).astype(int))[groups]
    elif kind=='spaced':index=groups%5
    else:raise KeyError(kind)
    assert np.array_equal(np.unique(index),np.arange(5))
    return [dict(key=k,plan=kind,fold=int(j),transit_id=r['transit_id'],t=r['t'],scan=g)for j,r,g in zip(index,d,groups)]
def main():
    key,tag,configs,power=sys.argv[1:5];conf=configs.split(',')
    ii=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    rep,j=divmod(ii,len(conf))
    kind,n,setup=conf[j].split('/')
    if len(sys.argv)>5:rep+=int(sys.argv[5])
    folds=split(key,kind);omit={r['transit_id']for r in folds if r['fold']==int(n)}
    def remove(k,tags):
        rows,meta,cm=source(k,tags)
        idx=[t for t,r in enumerate(meta)if r['transit_id']not in omit];link=set(idx)
        assert len(idx)==len(meta)-len(omit)and len(omit)>0
        data=[]
        for t in idx:
            v=list(rows[t])
            if t-1 not in link:v[9]=0.
            data.append(v)
        return data,[meta[t]for t in idx],cm
    ll.scans=remove
    case=sys.argv[6] if len(sys.argv)>6 else 'base'
    a.calc(key,f'{kind}{n}_'+setup,case,int(power),rep,tag,extra=key!='w14')
    if rep==0 and n=='0'and setup==('nohip'if key in ('w13','w03','w02','w16') else 'orbitacc'):
        vf.save(vf.OUT/tag/f'groups_{key}_{kind}.csv',folds)
if __name__=='__main__':main()
