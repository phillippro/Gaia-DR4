"""Sensitivity of the seven-visit astrometry calculation to integration,
stellar model and velocity law. Propagate every retained weighted state.
"""
from sum_view import *
def process():
    rows=pile('strata_*')
    assert len(rows)==1260
    old={}
    for p in sorted((D/'logs').glob('bd_r71oldstrata*.out')):
        for line in p.read_text().splitlines():
            if 'matched original likelihood' in line:
                old[line.split()[0]]=float(line.split()[-1])
    extra=[];count=0
    base=[r for r in rows if r['lag']=='0.0' and r['truth']=='drawn']
    assert len(base)==350
    assert len({r['key'] for r in base})==350
    for r in base:
        k=r['key'];d,=read(P.parent/('orbit_'+k+'.csv'))
        assert abs(float(d['logZ'])-float(r['logZ']))<1.e-8
        assert abs(float(d['ess'])-float(r['ess']))<1.e-5
        assert int(d['j'])==int(r['j'])
        if 'nights' not in d:
            assert k in old and old[k]<1e-5
            count+=1
        else:assert int(d['nights'])==22
        extra.append(dict(key=k,case=r['case'],rep=r['rep'],law=r['law'],planet=int(r['j'])%2,
                          points=r['n'],ess=r['ess'],lnZ=d['logZ'],error=d['error'],
                          reported=d.get('nights',''),check=old.get(k,''),seed=d['seed']))
    assert count==len(old)==48 and len(set(r['seed'] for r in extra))==len(extra)
    put('weights',extra)
    by='case rep truth lag method'
    results=[]
    for key,g in groups(rows,by).items():
        assert len(g)==14 and len({(r['j'],r['law']) for r in g})==14
        top=max(float(r['logZ']) for r in g)
        weights=[math.exp(float(r['logZ'])-top) for r in g]
        prob=[q/sum(weights) for q in weights]
        assert max(abs(x-float(r['prob'])) for x,r in zip(prob,g))<1.e-9
        law=sorted(set(r['law'] for r in g))
        derived=[('integrated',prob),('uniform14',[1./14]*14)]
        for host in [0,1]:
            derived.append(('host'+str(host),[q if int(r['j'])%2==host else 0. for r,q in zip(g,prob)]))
        for l in law:
            derived.append(('noise_'+l,[q if r['law']==l else 0. for r,q in zip(g,prob)]))
        for method,q in derived:
            t=[v*float(r['accepted']) for r,v in zip(g,q)]
            def weighted(k):
                return sum(a*float(r[k]) for a,r in zip(t,g))/sum(t)
            results.append(dict(zip(by.split(),key),weighting=method,log_integral=top+math.log(sum(weights)/14.),
                            share=sum(t)/sum(q),pA=sum(a*(int(r['j'])%2) for a,r in zip(t,g))/sum(t),
                            **{'s'+str(i):weighted('s'+str(i)) for i in [15,20,30,50,100]}))
    put('weight_runs',results)
    compare=[]
    for key,g in groups(results,'case truth lag method weighting').items():
        d=dict(zip('case truth lag method weighting'.split(),key))
        t=[r for r in g if r['rep'] in ('3','4')]
        assert len(t)==2
        log=[r['log_integral'] for r in t]
        # Equal integration weights reproduce the original validation
        # protocol. Evidence weights use the two held-out runs only.
        for s in ['pA','s15','s20','s30','s50','s100']:
            v=[r[s] for r in t]
            d[s]=st.mean(v);d[s+'_lo']=min(v);d[s+'_hi']=max(v)
        d['s30_Z']=sum(r['s30']*math.exp(r['log_integral']-max(log)) for r in t)/sum(math.exp(z-max(log))for z in log)
        d['n_runs']=len(g)
        d['s30_all']=st.mean(r['s30'] for r in g)
        d['s30_all_lo']=min(r['s30'] for r in g)
        d['s30_all_hi']=max(r['s30'] for r in g)
        compare.append(d)
    put('weights_summary',compare)
    x=read(D/'results'/'cd_sum_summary.csv')
    for r in compare:
        if r['lag']!='0.0' or r['weighting']!='integrated':continue
        p,=[q for q in x if q['program']=='protected7' and q['case']==r['case'] and q['truth']==r['truth'] and q['error']=='30']
        assert abs(r['s30']-float(p['average']))<.02
    print('Independent checks',len(old),max(old.values()),sum(int(r['points']) for r in extra))
if __name__=='__main__':process()
