"""Build a self-contained population explorer, using the saved measurements only."""
from files import *
import numpy as np, json
from population import posterior
from scipy.integrate import cumulative_trapezoid
from collections import defaultdict
def build():
    targets={r['key']:r for r in read(I/'sample.csv') if r['reference']=='1'}
    joint=read(I/'double_track.csv')
    indiv=read(O/'target_evidence.csv')
    runs=read(O/'robust_draws.csv')
    measured=read(O/'population.csv')
    limits=read(O/'matched_limits.csv')
    powers=read(O/'matched_draws.csv')
    tests=defaultdict(dict)
    for r in indiv:
        if r['low']!='100':continue
        law=r['law']
        if law in ['broad','lowMass10','highMass10']:continue
        tests[law].setdefault(r['method'],{})[r['key']]=float(r['BF'])
    for law,d in tests.items():
        if any(r['law']==law for r in joint):
            d['joint']=d['nominal'].copy()
            for r in joint:
                if r['law']==law:d['joint'][r['key']]=float(r['mix'])
    for name in ('mass30','mass75','group30','group60'):
        tests['q05to10'][name]={k:np.mean([float(r['BF']) for r in runs if r['model']==name and r['key']==k])for k in targets}
    extra=read(O/'benchmark_draws.csv')
    for law,name,method in [('analog','analog','nominal'),('analog_circ','analog','circular'),('half_light_effect','q05to10','flux')]:
        tests[name][method]={k:np.mean([float(r['BF']) for r in extra if r['law']==law and r['key']==k])for k in targets}
    database={}
    for law,models in tests.items():
        x=np.linspace(0.,1.,2001)
        tracks={}
        for method,values in models.items():
            assert set(values)==set(targets)
            estimate=posterior(values.values())['upper95']
            if method in ('mass30','mass75','group30','group60'):
                expected=one(read(O/'robust.csv'),method=method)
            elif law=='analog' or method=='flux':
                tag={'flux':'half_light_effect','circular':'analog_circ','nominal':'analog'}[method]
                expected=one(read(O/'benchmark.csv'),law=tag)
            elif method=='joint':
                expected=one(measured,law=law,low=100,method='pA_0.5',kind='one_fit_per_system',sample='ref22',prior='uniform')
            else:
                expected=one(measured,law=law,low=100,method=method,kind='gaia_B',sample='ref22',prior='uniform')
            assert abs(estimate-float(expected['upper95']))<1.e-9
            ll=np.prod(1.+x[:,None]*(np.array(list(values.values()))-1.),axis=1)
            cdf=cumulative_trapezoid(ll,x,initial=0);cdf/=cdf[-1]
            assert abs(np.interp(.95,cdf,x)-estimate)<1.e-5
            tracks[method]=dict(cdf=cdf[::10].round(6).tolist(),hi=estimate,
                low=posterior(values.values(),(1.,4.))['upper95'],
                ends=posterior(values.values(),(.5,.5))['upper95'],
                flags=int(expected['flags']) if 'flags' in expected else None)
        lt,pt=(read(O/'benchmark_limits.csv'),read(O/'benchmark_injections.csv')) if law=='analog'else (limits,powers)
        report=one(lt,law=law)
        order=sorted([(targets[r['key']]['system'],float(r['efficiency']))for r in pt if r['law']==law],key=lambda v:-v[1])
        assert len(order)==len(targets) and abs(sum(q for _,q in order)-float(report['expected']))<1.e-8
        database[law]=dict(models=tracks,rank=order,flags=float(report['expected']),quiet=float(report['all_miss']),
                           bound=float(report['upper95_mc'])if report['upper95_mc']else None)
    data=json.dumps(database,separators=(',',':'),ensure_ascii=False).replace('</','<\\/')
    page=(D/'view.html.in').read_text().replace('__DATA__',data)
    (D/'index.html').write_text(page)
    print(len(tests),'mass assumptions',sum(len(q) for q in tests.values()),'views',len(page),'characters')
if __name__=='__main__':build()
