"""Independent, standard-library audit for historical peak accounting. No model loading."""
import csv, gzip
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent
def readfile(p):
    if not p.is_file():p=Path(str(p)+'.gz')
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8') as f:
        return list(csv.DictReader(f))
def key(a):
    return (a['source_id'],a['trial'],a['hash'])
def hit(p,t):
    return abs(float(p)/float(t)-1)<0.05
def verify():
    a=readfile(D.parent.parent/'multi/retrospective.csv')
    c=readfile(D/'cases1617.csv')
    r=readfile(D/'recenter.csv')
    assert len({key(z) for z in a})==len(a)==4590
    cases={key(z):z for z in c};assert len(cases)==len(c)==1617
    refit={(key(z),z['branch']):z for z in r}
    assert len(refit)==len(r)==2040
    tally=Counter()
    names=[k[2:] for k in a[0] if k.startswith('p_') and k!='p_bin']
    assert len(names)==15
    for e in a:
        y=float(e['P'])
        valid=[k for k in names if e['p_'+k] and float(e['r_'+k])>=0]
        order=sorted(valid,key=lambda k:-float(e['r_'+k]))
        ok=[k for k in order if hit(e['p_'+k],y)]
        assert not set(ok).intersection(names[:3])
        assert (key(e) in cases)==bool(ok)
        if not ok:continue
        h=cases[key(e)]
        assert order[0]==e['primary_origin']==h['primary_origin'] and ok[0]==h['right_origin']
        assert int(h['n_hits'])==len(ok)
        assert (e['top1']=='True')==(h['top1']=='True')==(order[0]==ok[0])
        seen=[]
        for k in order:
            p=float(e['p_'+k])
            if not any(abs(p/q-1)<.02 for q in seen):
                seen.append(p)
        rank=next((j+1 for j,p in enumerate(seen) if hit(p,y)),0)
        assert rank==int(h['distinct_rank'])
        for v in (1,3,5):
            tally['top'+str(v)]+=int(0<rank<=v)
        tally['selected']+=e['v5_matched']=='True'
        tally['success']+=e['v5_matched']=='True' and rank==1
        for k in ok:
            z=refit[key(e),k]
            assert float(z['oldP'])==float(e['p_'+k])
            for q in ('narrow_gain','wide_gain'):assert float(z[q])>=-1e-8
        z=refit[key(e),ok[0]]
        tally['narrow']+=hit(z['narrowP'],y)
        tally['wide']+=hit(z['wideP'],y)
        tally['recentered']+=hit(z['newP'],y)
        tally['moved_and_improved']+=not hit(z['newP'],y) and float(z['delta_chi2'])>.01
        tally['both']+=hit(z['newP'],y) and hit(z['otherP'],y)
    s=readfile(D/'summary.csv')[0]
    for k,name in [('top1','first'),('top3','has3'),('top5','has5'),('selected','matched'),('narrow','narrow_hit'),
                   ('wide','wide_hit'),('recentered','recentered_hit'),('moved_and_improved','moved_out_improved'),
                   ('both','recentered_both_hit')]:assert tally[k]==int(s[name])
    assert tally['success']==tally['top1']==259
    print('All historical checks passed',dict(tally))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    verify()
