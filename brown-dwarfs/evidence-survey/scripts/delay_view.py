"""Control field estimates for HD 984. Do not convert a fringe into an orbit."""
from robust_summary import *
from math import hypot
base='gravity/astrometry/'
def dist(r,s,b=('east','north'),c=('east','north')):
    return hypot(*(float(r[i])-float(s[j]) for i,j in zip(b,c)))
def main():
    pred=read(base+'split984_prediction.csv')
    assert len(pred)==15 and len({v['seed'] for v in pred})==15
    assert all(float(r['max_im'])<float(r['epoch']) for r in pred)
    predictions=[]
    for (j,),rows in group(pred,'j').items():
        assert len(rows)==3
        r=dict(j=j,hypothesis=rows[0]['host'] or '0',mjd=rows[0]['epoch'])
        join(r,rows,'E025 E50 E975 N025 N50 N975 off025 off50 off975')
        predictions.append(r)
    summary('hd984_forecast',predictions)
    ref=next(x for x in predictions if x['j']=='0')
    cer=read(base+'split984_controls.csv')
    pol=read(base+'split984_comparison.csv')
    assert len(cer)==16 and len(pol)==8
    fixed=[]
    for t in pol:
        a,b=sorted([r for r in cer if r['variant']==t['variant'] and r['met']==t['met']],key=lambda z:z['pol'])
        assert a['pol']=='11' and b['pol']=='12'
        assert abs(dist(a,b)-float(t['separation']))<5.e-9
        for x,y in [(a,b),(b,a)]:
            assert dist(x,ref,('pred_E','pred_N'),('E50_mid','N50_mid'))<1.e-7
            assert abs(dist(x,x,c=('pred_E','pred_N'))-float(x['distance']))<5.e-8
            fixed.append(dict(mode=x['variant'],method=x['met'],pol=x['pol'],east=x['east'],north=x['north'],
                 distance=x['distance'],cross_pol=t['separation'],time_halves=x['halves'],max_omit=x['omit_max'],
                 integrated_distance=t['distance'],interpolation=x['interp'],mjd_start=x['lag_first'],mjd_end=x['lag_last']))
    summary('hd984_split',fixed)
    delay=stack(base+'delay984_[0-9][0-9].csv')
    top=[x for x in delay if x['test']=='all' and x['rank']=='1']
    assert len(top)==24 and len(set(q['id'] for q in top))==24
    out=[];effects=[]
    for r in top:
        d={k:r[k] for k in 'id mode pol degree interval groups nrow east north E N distance error rotation recovery direct_error phase_error injection_error'.split()}
        assert min(float(r['gain']),float(r['at_ref']))>=0.
        assert abs(dist(r,r,c=('E','N'))-float(r['distance']))<1.e-8
        assert max(float(r[t]) for t in ('error','direct_error'))<.1
        assert max(float(r[t]) for t in ('rotation','recovery','phase_error','injection_error'))<1.e-6
        if r['mode'] in ('pair','later'):
            assert dist(r,ref,('E','N'),('E50_mid','N50_mid'))<1.e-7
            y,=[q for q in top if all(r[k]==q[k] for k in ('mode','degree','interval')) and r['pol']!=q['pol']]
            d.update(cross_pol=dist(r,y),edge_room=79.-max(abs(float(r['east'])-82.32),abs(float(r['north'])-213.373)))
        tests={q['test']:q for q in delay if q['id']==r['id'] and q['rank']=='1'}
        assert len(tests)>6
        for k in ('drop','omit','only'):
            vals=[dist(r,s) for key,s in tests.items() if key.startswith(k)]
            if vals:
                d[k+'_max']=max(vals);d[k+'_median']=median(vals)
        if 'first' in tests:d['time_halves']=dist(tests['first'],tests['last'])
        for key,g in tests.items():
            effects.append(dict(id=r['id'],mode=r['mode'],pol=r['pol'],test=key,shift=dist(r,g),distance=g['distance'],
                       east=g['east'],north=g['north'],nrow=g['nrow'],improvement=g['loss']))
        out.append(d)
    summary('hd984_delay',out);summary('hd984_delay_tests',effects)
if __name__=='__main__':main()

