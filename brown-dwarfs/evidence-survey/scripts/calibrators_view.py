"""Reduce held-out optical calibration experiments and keep adverse cases.
Uses the integer counts. No re-use of the simulations to train the likelihood.
"""
from resilient_view import read,by,avg,D,st,csv
P=D/'spectral'/'profiles'/'precision'
def rows(key):return read(P/(key+'.csv'))
def output(label,data):
    file=D/'results'/('cd_precision_'+label+'.csv')
    with file.open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(data[0]));w.writeheader();w.writerows(data)
    print(label,len(data))
def summary():
    checks=by(rows('checks'),'design')
    assert len(checks)==6
    cond=rows('conditions')
    assert len(cond)==23
    types={r['error']:r['group'] for r in cond}
    zero,=[r['error'] for r in cond if r['type']=='one' and r['floor']=='0' and r['glitch']=='0']
    assert zero=='0'
    sums=[];scenarios=[];thresholds=[];seen=[]
    for key,c in sorted(checks.items()):
        assert len(c)==6 and max(float(r['error']) for r in c)<1.e-6
        thresholds+=rows('rules_'+key)
        test=by(rows('rates_'+key),'rule')
        conditions=by(rows('rules_'+key),'rule')
        assert set(test)==set(conditions) and len(test)==24
        for i,rv in conditions.items():
            assert len(rv)==2 and set(r['cal'] for r in rv)=={'3','4'}
            r0,r1=rv
            assert r0['cal']==r1['test'] and r1['cal']==r0['test']
            cfg={k:c[0][k] for k in 'design index program lost model n visits'.split()}
            cfg.update({k:r0[k] for k in 'scope stat alpha rule'.split()})
            assert all(r0[k]==r1[k] for k in ('scope','stat','alpha'))
            ident=tuple(cfg.values())
            assert ident not in seen
            seen.append(ident)
            z=test[i]
            assert len(z)==23*5*3*2
            assert len({(r['cal'],r['truth'],r['world'],r['error']) for r in z})==len(z)
            for r in z:
                a,b,c0,c1=(int(r[k]) for k in ('y0','y1','n0','n1'))
                assert 0<=a<=c0 and 0<=b<=c1 and c0+c1==24576
                r.update(noA=a/c0,A=b/c1,rate=(a+b)/(c0+c1))
            def null(g):
                return max((r[a],' '.join([r['cal'],r['truth'],r['world'],r['error'],a]))
                           for r in g if r['truth'] in ('response','steady') for a in ('noA','A'))
            def minimum(g):
                return min((r[a],' '.join([r['cal'],r['world'],r['error'],a]))
                           for r in g if r['truth']=='target' for a in ('noA','A'))
            def clean(g,k):
                return [r for r in g if r['truth']==k and r['world']=='empirical']
            for j,w in by(z,'error').items():
                a=clean(w,'target');l,u=null(w);b,v=minimum(w)
                assert len(w)==30 and len(a)==2
                scenarios.append(dict(**cfg,**cond[int(j)],fp=l,null_case=u,
                         target=avg(a,'rate'),noA=avg(a,'noA'),A=avg(a,'A'),minimum=b,
                         coupled=avg(clean(w,'coupled'),'rate'),shift=avg(clean(w,'shift'),'rate')))
            t=[r for r in z if r['error']=='0']
            a=clean(t,'target')
            x=dict(**cfg,cut3=float(r0['cut']),cut4=float(r1['cut']),target=avg(a,'rate'),
                   lower=min(r['rate'] for r in a),upper=max(r['rate'] for r in a),
                   noA=avg(a,'noA'),A=avg(a,'A'),broad=avg(clean(t,'coupled'),'rate'),
                   shift=avg(clean(t,'shift'),'rate'))
            for label,groups in [('quoted',['single']),('grid',['single','grid']),
                ('between',['interior']),('tested',['single','grid','interior']),('outside',['outside'])]:
                sample=[r for r in z if types[r['error']] in groups]
                l,u=null(sample);b,w=minimum(sample)
                x['fp_'+label]=l;x['case_'+label]=u
                x['worst_'+label]=b;x['min_'+label]=w
            sums.append(x)
    assert len(sums)==144 and len(scenarios)==144*23 and len(thresholds)==288
    output('summary',sums);output('scenarios',scenarios);output('thresholds',thresholds)
if __name__=='__main__':summary()
