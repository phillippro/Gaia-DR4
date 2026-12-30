"""Compare the two orientations of physical orbit insertion and check loops.

The two insertions of B are the quantities closest to the scientific
question. Estimate each directly. Keep the larger ambiguity that arises
when a stellar orbit has unresolved aliases, even if B is well integrated.
"""
from robust_summary import *
import numpy as np
names='A0 B0 AB_A AB_B AA_A'.split()
pairs=['01','02','13','23','14']
def load():
    t=stack('tables/mpath_*csv')
    checks=stack('tables/mcheck_*csv')
    allrows=checks+t
    assert len({r['seed'] for r in allrows})==len(allrows)
    assert max(floats(allrows,'forward_jac'))<1.e-8
    assert max(floats(allrows,'check'))<1.e-8
    assert max(floats(allrows,'back_ln'))<1.e-4 and max(floats(allrows,'back_pos'))<5.e-6
    assert max(floats(allrows,'back_jac'))<1.e-8
    for r in allrows:
        e=int(r['edge'])
        assert r['lo']+r['hi']==pairs[e] and 0.<float(r['covered'])<=1.
        r['link']=names[e];r['ratio']=exp(float(r['logratio']))
        r['fraction']=float(r['ancestors'])/float(r['n'])
    summary('map_insert_tests',checks);summary('map_insert_samples',t)
    return t
def report():
    t=load()
    info=group(read('results/map_links.csv'),'key case link')
    stats=[];loops=[];runs=[]
    for k,s in sorted(group(t,'key case hd label').items()):
        b=dict(zip('key case hd label'.split(),k))
        byedge=group(s,'link');full={}
        for (name,),g in sorted(byedge.items()):
            u=group(g,'rep reverse')
            assert len(u)==len(g)
            base=dict(b,link=name,total=len(g))
            ratio={}
            for (rep,),w in sorted(group(g,'rep').items()):
                if len(w)<2:continue
                ff,rr=sorted(w,key=lambda z:z['reverse'])
                a,c=map(float,[ff['logratio'],rr['logratio']])
                ratio[rep]=[a,c]
                runs.append(dict(b,rep=rep,link=name,forward=a,reverse=c,gap=c-a,
                        ratio_forward=exp(a),ratio_reverse=exp(c),nested=ff['nested'],
                        min_fraction=min(floats(w,'fraction'))))
            if not ratio:continue
            full[name]=ratio
            sel=[r for r in g if r['rep'] in ratio]
            out=join(dict(base,repeats=len(ratio)),sel,'logratio ratio steps ancestors fraction covered nested elapsed')
            ab=np.array(list(ratio.values()))
            out.update(forward=exp(median(ab[:,0])),reverse=exp(median(ab[:,1])),
                   gap=max(abs(ab[:,1]-ab[:,0])),range=np.ptp(ab),paired_spread=np.ptp(ab.mean(1)))
            comp=info.get((b['key'],b['case'],name))
            if comp:
                old,=comp;out.update(BAR=float(old['BF']),BAR_offset=float(old['bridge_mid'])-out['logratio_mid'],
                      overlap_min=float(old['overlap_lo']))
                # A numerical reporting convention, not an inference threshold.
                out['reproducible_0p2']=int(len(ratio)>=3 and out['gap']<.2 and out['paired_spread']<.2 and abs(out['BAR_offset'])<.2)
            stats.append(out)
        if set(names[:4])<=set(full):
            for rep in sorted(set.intersection(*[set(full[k]) for k in names[:4]])):
                for i in (0,1):
                    x,y,z,w=[full[v][rep][i] for v in names[:4]]
                    # If an unlocalized planet has P=pi, the exact B ratio lies between
                    # these conditional endpoints for every 0 <= pi <= 1.
                    loops.append(dict(b,rep=rep,reverse=i,closure=x+z-y-w,A0=exp(x),B0=exp(y),
                          AB_A=exp(z),AB_B=exp(w),bound_min=exp(min(y,z)),bound_max=exp(max(y,z)),
                          alternative_AB_A=exp(y+w-x),alternative_B0=exp(x+z-w)))
    summary('map_insert_repeats',runs)
    summary('map_insert_edges',stats)
    summary('map_insert_loops',loops)
if __name__=='__main__':report()
