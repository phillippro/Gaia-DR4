"""Iterate both velocity jitter and line-shape quadratures for challenging
pixel controls. Check the amplitude, log normalizer and log difference.
"""
from clock_inject import *
def close(a,b):
    w={v['label']:v for v in a}
    z={v['label']:v for v in b}
    assert sorted(w)==sorted(z) and len(z)==7
    def err(k):return max(abs(float(w[t][k])-float(z[t][k])) for t in w if w[t].get(k,'')!='')
    return max(err('ln'),err('delta'))<.0001 and max(err('K1'),err('K2'),err('sd1'),err('sd2'))<.0001 and err('J')<.005
def pairs():
    rows={}
    for p in sorted(C.glob('amplitude_*.csv')):
        for a in cl.load(p):
            key=tuple(a[h] for h in ['tag','extraction','held'])
            rows.setdefault(key,{36:[],60:[]})[int(a['jitter_order'])].append(a)
    assert len(rows)==200
    return rows
def plan():
    return [k for k,a in sorted(pairs().items())if not close(a[36],a[60])]
def test(i):
    tag,k,held=plan()[i]
    prev=pairs()[tag,k,held][60]
    old=cl.spec
    cl.spec=lambda a,b:spec(C/f'shift_{tag}_{a}.npz',b)
    out=[]
    try:
        for n,m in [(32,92),(44,120),(58,144)]:
            more=cl.one(k,held,n if k!='standard'else 0,m)
            out.extend(dict(tag=tag,**v) for v in more)
            success=close(prev,more)
            print(i,tag,k,held,n,success,flush=True)
            if success:break
            prev=more
        assert success
    finally:cl.spec=old
    cl.put(C/f'precise_{tag}_{k}_{held}.csv',out)
if __name__=='__main__':
    if sys.argv[1]=='plan':print(len(plan()),plan()[:2])
    else:test(int(os.environ['SLURM_ARRAY_TASK_ID']))
