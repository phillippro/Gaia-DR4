"""Compact diagnostics of independent Newtonian integrations starting from the binary."""
from model import *
import collections
def table(tags):
    out=[]
    for path in sorted((D/'fromnull').glob('*.csv')):
        if path.stem.split('_')[0] in tags:out.extend(read('fromnull/'+path.stem))
    return out
def assess(rows):
    keep=np.array([int(r['keep']) for r in rows],bool)
    good=[r for r in rows if int(r['keep'])]
    assert len(good)>0 and all(q['out']=='pass' for q in good)
    w=np.array([np.exp(float(v['logw'])) for v in good])
    assert np.isfinite(w).all()
    val=w.sum()/len(rows);w/=w.sum()
    d=collections.defaultdict(float)
    for r,a in zip(good,w):d[(r['rep'],r['index'])]+=a
    z=dict(n=len(rows),good=len(good),unconditional=val,neff=1./(w@w),wmax=max(w),
           n_binary=len(d),n_eff_binary=1./sum(u*u for u in d.values()),peak_binary=max(d.values()))
    for name in ('mass','P','frac','e','dx','logw','shift'):
        a=np.array([float(r[name]) for r in good])
        order=np.argsort(a);v=w[order]
        for p,u in zip(['05','50','95'],np.interp([.05,.50,.95],np.cumsum(v)-.5*v,a[order])):z[name+p]=u
    if good[0]['law']=='dynamical':
        for k in ['energy','angular']:
            z[k]=max(float(r[k]) for r in good)
            assert z[k]<1.e-7
    for k in ['range','arc','negligible','escape','encounter','axis','unbound','peri']:z['n_'+k]=sum(q['out']==k for q in rows)
    return z
def run(label,tags):
    data=table(tags)
    sets=collections.defaultdict(list)
    for r in data:sets[r['case'],r['model'],r['law'],r['years']].append(r)
    assert len(sets)==4
    out=[];tail=[]
    for (k,j,law,y),rows in sets.items():
        nrep=4 if k=='full' else 2
        feeds=set((r['tag'],r['rep'],r['block'],r['i']) for r in rows)
        assert len(feeds)==len(rows)
        for tag in tags:
            a=[r for r in rows if r['tag']==tag]
            assert len(a)==nrep*int(a[0]['n'])*int(a[0]['ng'])
        for i in [str(v) for v in range(nrep)]+['mix']:
            a=rows if i=='mix' else [q for q in rows if q['rep']==i]
            head=dict(experiment=label,case=k,model=j,law=law,years=y,rep=i,tags=' '.join(tags))
            out.append(dict(head,**assess(a)))
            for rank,r in enumerate(sorted((r for r in a if r['keep']=='1'),key=lambda t:-float(t['logw']))[:5]):
                tail.append(dict(experiment=label,summary=i,rank=rank+1,**r))
    save('nullstats/'+label,out);save('nullstats/rare_'+label,tail)
if __name__=='__main__':
    _,it,name,seq=sys.argv
    run(name,seq.split(','))
