"""Consistency and decision summary for blinded, shared-reference predictions."""
from robust_summary import *
import itertools
a=stack('spectral/reserved_rawseg*.csv')
assert len(a)==252
for r in a:
    assert r['second']>r['first'] and int(r['n'])==65536
    for key in ['observation','physical','conditional']+(['inner'] if r['obs']!='RV' else []):
        x=[float(r[key+i]) for i in ('05','16','50','84','95')]
        assert sorted(x)==x
    if r['model']=='none' and r['obs']!='RV':assert float(r['inner95'])==float(r['inner05'])==0.
    p=float(r['p_positive'])
    assert -1e-11<=p<=1.+1e-11
    r['p_positive']=min(max(0.,p),1.)
for (tag,model),g in group(a,'tag model').items():
    rv={(u['first'],u['second']):float(u['mean']) for u in g if u['obs']=='RV'}
    assert len(rv)==15 and len(g)==21
    for i,j,k in itertools.combinations(sorted(set(itertools.chain.from_iterable(rv))),3):
        assert abs(rv[i,j]+rv[j,k]-rv[i,k])<1.e-6
summary('reserved_contrasts',a)
out=[]
for key,rows in group(a,'obs first second unit formal').items():
    y=dict(zip('obs first second unit formal'.split(),key))
    for tt in ('none','B','peak','alias'):
        q=[r for r in rows if r['model']==tt]
        assert len(q)==3
        for k in ('p_positive','observation05','observation50','observation95'):
            x=floats(q,k)
            y[tt+'_'+k]=median(x);y[tt+'_'+k+'_min']=min(x);y[tt+'_'+k+'_max']=max(x)
    out.append(y)
summary('reserved_checks',out)
