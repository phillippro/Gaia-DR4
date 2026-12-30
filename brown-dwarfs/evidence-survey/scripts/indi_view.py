"""Combine the independent ε Indi fits without pooling duplicate epochs."""
from robust_summary import *
def avg(x):return sum(x)/len(x)
rename={'01':'A0','02':'B0','13':'AB_A','23':'AB_B','12':'BA'}
def process():
    w=stack('indi/ratios/*.csv')
    g=group(w,'case rep')
    cubes=[];lookup={};edges=[];post=[]
    for (case,rep),data in g.items():
        for law in ['physical','common']:
            a=dict(case=case,rep=int(rep),law=law);q={}
            for (edge,),z in group(data,'change').items():
                assert len(z)==(1 if edge=='12' else 3)
                y=floats(z,'log_'+law);k=rename[edge];m=q[k]=avg(y)
                v=dict(**a,edge=k,log=m,bf=exp(m),scramble=max(y)-min(y),
                    nested=avg(floats(z,'nested_'+law)),overlap=min(floats(z,'overlap')),
                    miness=min(min(floats(z,h)) for h in ['eff0','eff1']),
                    maxw=max(max(floats(z,h)) for h in ['max0','max1']))
                v['shift']=v['nested']-m
                edges.append(v)
            assert len(q)==5
            q['AB0']=.5*(q['A0']+q['AB_A']+q['B0']+q['AB_B'])
            a.update({k:exp(v) for k,v in q.items()})
            a.update(closure1=q['BA']+q['A0']-q['B0'],closure2=q['BA']+q['AB_B']-q['AB_A'])
            cubes.append(a)
            lookup[case,rep,law]=a
    summary('indi_runs',cubes);summary('indi_edges',edges)
    rows=[]
    for (case,law),z in group(cubes,'case law').items():
        a=dict(case=case,law=law,n=len(z))
        for k in list(rename.values())+['AB0']:
            y=floats(z,k)
            a.update({k:median(y),k+'_min':min(y),k+'_max':max(y)})
        u=[r for r in edges if r['case']==case and r['law']==law]
        a.update(min_ess=min(floats(u,'miness')),min_overlap=min(floats(u,'overlap')),
              max_draw=max(floats(u,'maxw')),max_nested=max(map(abs,floats(u,'shift'))),
              max_closure=max(abs(t) for k in ['closure1','closure2'] for t in floats(z,k)))
        a['flag']=int(a['n']<2 or a['min_ess']<100 or a['max_draw']>.05 or a['max_closure']>.15 or
                    any(log(a[k+'_max']/a[k+'_min'])>.30 for k in rename.values()))
        rows.append(a)
    summary('indi_odds',rows)
    datasets=stack('indi/fits/*.csv')
    for (case,model),s in group(datasets,'case model').items():
        d=[r for r in s if (case,r['rep']) in g]
        if not d:continue
        a=dict(case=case,model=model,n=len(d),nobs=d[0]['nobs'])
        for k in d[0]:
            if k.startswith('physical_'):
                f=k[9:];y=floats(d,k)
                if not y:continue
                a[f]=median(y)
                if f.endswith('_m95'):a[f+'_min']=min(y);a[f+'_max']=max(y)
        post.append(a)
    summary('indi_binary',post)
    cells=[];details=[]
    for c in stack('indi/regions/*.csv'):
        if (c['case'],c['rep']) not in g:continue
        r=lookup[c['case'],c['rep'],'physical']
        k={'1':'A0','2':'B0','3':'AB_A' if c['side']=='Bb' else 'AB_B'}[c['model']]
        c.update(measure=k,bf=float(c['factor'])*r[k])
        details.append(c)
    for key,d in group(details,'case model side measure lo hi f0 f1').items():
        a={k:d[0][k] for k in 'case model side measure lo hi f0 f1 prior'.split()}
        u=floats(d,'bf')
        a.update(n=len(u),ess=min(floats(d,'ess')),largest=max(floats(d,'maximum')),post=median(floats(d,'post')),
            bf=median(u),bf_min=min(u),bf_max=max(u))
        a['flag']=int(len(u)<2 or a['ess']<50 or a['largest']>.10 or min(u)<=0. or max(u)>2.*min(u))
        if not a['flag']:join(a,d,'m05 m16 m50 m84 m95',stats=(median,),dst=('',))
        cells.append(a)
    summary('indi_regions',cells)
if __name__=='__main__':process()
