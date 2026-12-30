"""What period ranges actually predict a coherent modulation?

Keep every dependent extraction separate. The split-lane quantities test
grid convergence at a quarter of the final frequency density, never the
distribution of an estimator among stars.
"""
from robust_summary import *
def run(part):
    a='spectral/profiles/clock/spin/'
    trials=stack(a+'survey_*.csv')+stack(a+'high_*.csv')+stack(a+'edge_*.csv')
    peaks=stack(a+'peak_survey_*.csv')+stack(a+'peak_high_*.csv')+stack(a+'peak_edge_*.csv')
    top=group(peaks,'case band reference order')
    checks=[];details=[];extra=[];out=[]
    cases=group(trials,'case band reference')
    if not part:assert len(cases)==45*2*3
    for k,g in cases.items():
        i,band,ref=k
        expected={36:24,64:48}
        if band=='slow' or int(i) in (0,1,2,5,7,9,20,22,27):expected.update({96:72,120:96})
        assert len(set(r['order'] for r in g))==len(g)
        if band=='slow':expected.update({128:256,136:512})
        if not part:assert set(int(r['order'])for r in g)==set(expected)
        for row in g:
            assert abs(float(row['log1'])-float(row['log0'])-float(row['delta']))<1.e-6
            assert float(row['err'])<2.e-6 and int(row['step'])==expected[int(row['order'])]
            assert abs(float(row['span'])-(850.7 if row['nt']=='23' else 799.89))<.015 and int(row['n_freq'])%4==0
            assert abs(float(row['cut'])-(max(float(row['lane'+str(q)])for q in range(4))-min(float(row['lane'+str(q)])for q in range(4))))<1.e-7
        q,u=sorted(g,key=lambda r:int(r['order']))[-2:]
        order=u['order']
        e=abs(float(u['delta'])-float(q['delta']))
        f=abs(float(u['flat'])-float(q['flat']))
        checks.append(dict(case=i,band=band,reference=ref,old=q['order'],new=order,
                    err=max(floats(g,'err')),diff=e,flat=f,lane=float(u['cut']),previous=float(q['cut'])))
        z=sorted(top[k+(order,)],key=lambda r:int(r['j']))
        assert 1<=len(z)<=12 and abs(float(z[0]['delta'])-float(u['peak']))<1.e-6
        assert abs(float(z[0]['P'])-float(u['best']))<1.e-6
        assert 0.<float(u['share'])<1.000001
        assert float(u['peak'])>=float(u['delta'])
        u.update(change=e,dflat=f)
        details.append(u);extra+=z
    for k,g in group(details,'case reference').items():
        slow,=[r for r in g if r['band']=='slow']
        fast,=[r for r in g if r['band']=='fast']
        z={s:slow[s]for s in 'case reference reduction component rho jcor scale nt dim span'.split()}
        for s in z:assert slow[s]==fast[s]
        z.update(slow=slow['delta'],fast=fast['delta'],margin=float(slow['delta'])-float(fast['delta']),
              flat_margin=float(slow['flat'])-float(fast['flat']),peak_s=slow['peak'],peak_f=fast['peak'],
              days=slow['best'],hours=fast['hours'],area_s=slow['share'],area_f=fast['share'],
              J=slow['J0'],Js=slow['J1'],Jf=fast['J1'],
              slow_n=slow['n_freq'],fast_n=fast['n_freq'],maxerr=max(max(t['change'],t['dflat'])for t in g),
              top_quarter=max(float(t['cut'])for t in g),base_diff=abs(float(slow['log0'])-float(fast['log0'])))
        z.update({k:fast[k] for k in ('band2','band3','band6','band12')})
        z['flag']=int(z['maxerr']>.001 or z['base_diff']>.001 or z['top_quarter']>.02)
        out.append(z)
    p=('partial_'if part else '')+'cd_spin'
    for name,v in [('_peaks',extra),('_grid',details),('_checks',checks),('',out)]:
        summary(p+name,sorted(v,key=lambda x:(int(x['case']),x['reference'],x.get('band',''))))
    print('bounds',max(t['maxerr']for t in out),max(t['top_quarter']for t in out),
          max(r['err']for r in checks),sum(t['flag']for t in out))
if __name__=='__main__':run('--part'in sys.argv)
