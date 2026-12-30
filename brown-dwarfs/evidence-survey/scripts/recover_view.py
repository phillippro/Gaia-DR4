"""Blind sky-only search calibration. Count host and frequency independently."""
from robust_summary import *
from statistics import mean
def total(v,k):return sum(int(r[k] or 0)for r in v)
def run():
    a=stack('cold/recovered/rank_*csv')
    b=stack('cold/recovered/scores_*csv')
    assert len(a)==78
    assert len(set(r['seed']for r in a))==len(a)
    for v,t in [('qr',1.e-5),('single',.001),('whiten',.0001)]:
        assert max(floats(a,v))<t
    out=[]
    for (k,op),g in sorted(group(a,'key op').items()):
        q=dict(key=k,op=op,anchors=len(g),nnull=total(g,'nnull'),nG=g[0]['nG'],nH=g[0]['nH'],nfreq=g[0]['nfreq'])
        join(q,g,'tail Atail Btail Astat Bstat AP BP cut01 cut05 chi dof jitA jitB match01 match05 nullA')
        for t in ('match01','match05','nullA'):q[t]=mean(floats(g,t))
        assert .0025<q['match01']<.019 and .03<q['match05']<.07
        out.append(q)
    assert len(out)==9
    summary('sky_search_anchors',a)
    summary('sky_search',out)
    for r in b:
        assert int(r['trials'])in (1536,384)
        if r['kept']=='0':
            assert not r['hits']
            continue
        assert int(r['hits'])<=int(r['nright'])<=int(r['kept'])
        assert abs(float(r['detect_any'])-float(r['wrong'])-float(r['correct']))<1.e-9
        assert abs(float(r['correct'])-float(r['alias'])-float(r['recovered']))<1.e-9
    summary('sky_injection',b)
    s=[r for r in b if r['op']=='base'and int(r['guard'])==0]
    assert total(s,'trials')==700416
    rows=[]
    for (key,op,kind,host,value,guard),g in sorted(group(b,'key op kind host test guard').items()):
        for band,start,end in [('short',.5,40.),('common',8.,300.),('full',.5,300.)]:
            sel=[r for r in g if float(r['lo'])>=start and float(r['hi'])<=end]
            assert len(sel)==(6 if band=='full'else 4)
            n=total(sel,'kept')
            q=dict(key=key,op=op,kind=kind,host=host,test=value,guard=guard,band=band,start=start,end=end,
                   trials=total(sel,'trials'),kept=n,coverage=n/total(sel,'trials'))
            if n:
                for t in ('hits','nright','nwrong'):q[t]=total(sel,t)
                for t in ('recovered','correct','wrong','detect_any','alias','oracle','at5','at10'):
                    q[t]=sum(float(r[t] or 0)*int(r['kept'])for r in sel)/n
                assert abs(q['recovered']-q['hits']/n)<1.e-10
            rows.append(q)
    summary('sky_bands',rows)
    for mass in (1,3,5,10,13,25):
        z=[r for r in rows if r['op']=='base'and r['guard']=='5'and r['kind']=='mass'and
           r['host']=='B'and float(r['test'])==mass and r['band']=='short']
        print(mass,*[sum(int(r[t])for r in z)for t in ('kept','hits','nright','nwrong')])
if __name__=='__main__':run()
