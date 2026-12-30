"""Check the assignment of Gaia single-transit features to nine primary stars."""
from robust_summary import *
F='cold/rvs_control/';G=F+'cores/';H=F+'diagnostic/'
def main():
    ep=read(F+'epochs.csv')
    assert len(ep)==len({a['tid']for a in ep})==258
    assert len(group(ep,'key'))==9 and max(abs(float(r['offset_s']))for r in ep)<.01
    ids={r['tid']:r for r in ep}
    U=stack(H+'summary*.csv');V=stack(H+'single*.csv');C=stack(G+'main*.csv');E=stack(G+'visit*.csv')
    assert len(U)==101 and len(C)==25
    for A,B,cols in [(U,V,'key ref mask weight filt'),(C,E,'key ref offset scale weight filt')]:
        m=group(B,cols)
        assert len(m)==len(A)
        for r in A:
            z=m[tuple(r[k]for k in cols.split())]
            assert len({q['tid']for q in z})==len(z)==int(r['n'])
            for a in z:assert ids[a['tid']]['key']==a['key']and ids[a['tid']]['v']==a['v']
            r.update(loo_const_minus_free=sum(floats(z,'looDiff')),loo_pos=sum(i>0. for i in floats(z,'looDiff')))
    L=stack(G+'depth*.csv')
    assert max(floats(L,'check'))<1e-6 and max(floats(C,'identity'))<1e-5 and len(L)==len(E)
    z=stack(G+'pair*.csv')
    assert len(z)==48 and len({r['tid1']for r in z})==2
    assert len(group(z,'ref mask weight tid1'))==48
    assert all(float(r['v05'])<0.<float(r['v95'])for r in z if r['mask']=='line'and r['weight']=='main')
    A=[r for r in U if r['key']=='w34' and r['mask']=='metal' and r['weight']=='main'and r['filt']=='clean']
    assert len(A)==7
    print('metal',min(floats(A,'v50')),max(floats(A,'v50')))
    summary('stellar_pixels',U);summary('stellar_pixel_epoch',V);summary('stellar_cores',C)
    summary('stellar_core_epoch',E);summary('stellar_core_depth',L);summary('stellar_rv_pairs',z)
    summary('stellar_core_grid',stack(G+'width*.csv'))
    t=stack(F+'opt_specRef*.csv');assert len(t)==156
    a=[]
    for k,g in group(t,'ref mask hp').items():
        row=max(g,key=lambda q:float(q['explain']))
        a.append(row)
    assert len(a)==24
    summary('usco_optical',a)
    out=[]
    for (key,),g in group(ep,'key').items():
        x=[r for r in g if r['keep']=='1'];s=[r for r in x if r['valid']=='1']
        h=dict(key=key,A=g[0]['sid'],n=len(g),use=len(x),rv_good=len(s),broad_good=sum(r['bvalid']=='1'for r in s))
        join(h,x,'snr v err out')
        out.append(h)
    summary('stellar_rvs_data',out)
    for name in ['stellar_pixels','stellar_cores','usco_optical']:assert len(read(R/f'{name}.csv'))>0
if __name__=='__main__':main()
