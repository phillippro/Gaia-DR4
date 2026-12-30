"""Matched Hipparcos comparison stars for the stellar signal of HIP 54597.

Control ranks include unresolved binaries and known accelerators. The
capped prior conditions on the same projected axis and host scale for all.
The supplementary angle experiment leaves the sky node free in both models.
"""
from field_view import *
F=ref+'hip14/'
def rows():
    a=read(F+'sample.csv');b=read(F+'summary.csv')
    r=stack(F+'panel/panel*csv')
    e=stack(F+'capFull/score*csv')
    s=stack(F+'capFull/angles*csv')
    tag=nss(F)
    assert len(a)==96 and len(b)==89 and len(r)==380 and len(e)==228
    assert len(set(x['hip']for x in a))==len(set(x['source_id']for x in a))==len(a)
    assert len(set(q['source_id']for q in r))==76
    ang=group(s,'source_id scenario');caps={(q['source_id'],q['scenario']):q for q in e}
    assert len(caps)==len(e)
    for idx,y in caps.items():
        h=ang[idx]
        assert len(h)==int(y['phases'])and len(h)==len(set(z['index']for z in h))
        assert abs(avg(h,'logZ')-float(y['averaged']))<1.e-8
        assert abs(float(y['gain'])-(float(y['capped'])-float(y['averaged'])))<1.e-8
        assert float(y['qr'])<2.e-7 and float(y['delta'])<1.e-4
        assert int(y['better'])==sum(float(v['logZ'])>float(y['capped'])for v in h)
    times={x['source_id']:int(x['n'])for x in read(F+'counts.csv')}
    control={x['source_id']:x for x in a}
    used={x['source_id']:x for x in b if x['px']}
    out=[]
    repeats=Counter(r['source_id']for r in read(F+'repeats.csv'))
    for x in a:
        i=x['source_id']
        why='included' if i in used else 'unsupported Hipparcos solution' if any(r['source_id']==i for r in b) else 'Hipparcos metadata mismatch'
        out.append(dict(**x,status=why,Gaia=times[i],duplicates=repeats[i],nss=tag.get(i,'')))
    assert len(used)==75 and set(times)==set(control)
    assert {x['source_id']for x in r if x['target']=='0'}==set(used)
    summary('hip54597_panel_selection',out)
    table=[];summaryrows=[]
    for z in r:
        i=z['source_id'];key=(i,z['scenario'])
        assert float(z['direct_check'])<2.e-7 and max(abs(float(z['change'+s]))for s in ('025','080'))<1.e-5
        q=dict(**z)
        if z['target']=='0':
            src=control[i]
            assert times[i]==int(z['nG'])and i in used
            q.update({k:src[k]for k in ('ruwe','unreliable_astrometry','ipd_frac_multi_peak','dG','dc','saved')})
            q['nss']=tag.get(i,'')
        if key in caps:
            rec=caps[key];assert rec['hip']==z['hip']
            for name in ('cosmax','axismax','capped','averaged','gain','better','phases','delta','qr'):
                q[name]=rec[name]
        table.append(q)
    for idx,g in labels(table,'scenario'):
        target,=[z for z in g if z['target']=='1']
        controls=[z for z in g if z['target']=='0']
        assert len(controls)==75 and sum(z['sol']=='5'for z in controls)==73
        for cut,subset in [('all',controls),('5p',[x for x in controls if x['sol']=='5']),
                           ('noNSS',[x for x in controls if not x['nss']]),('new',[x for x in controls if int(x['saved'])==0])]:
            for angle in ('physical025','physical080','capped','averaged','gain'):
                if not angle in target:continue
                scores=floats(subset,angle)
                t=float(target[angle]);wins=[x for x in subset if float(x[angle])>t]
                assert len(scores)==len(subset)
                maxn=max(subset,key=lambda x:float(x[angle]))
                a=dict(**idx,sample=cut,term=angle,n=len(scores),value=t,higher=len(wins),fraction=len(wins)/len(scores),
                        higher_NSS=sum(bool(x['nss'])for x in wins),highest=max(scores),highest_HIP=maxn['hip'],
                        median=median(scores),p90=part(scores,.90),relative_to_max=t-max(scores))
                if angle=='physical025':
                    a['higher_near_pole']=sum(min(float(u['mean_i025']),180.-float(u['mean_i025']))<=10. for u in wins)
                summaryrows.append(a)
    summary('hip54597_panel',table)
    summary('hip54597_panel_rank',summaryrows)
    summary('hip54597_pericentre',[v for v in s if v['hip']=='54597'])
if __name__=='__main__':rows()
