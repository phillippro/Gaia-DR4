"""Survey of the remaining wide typed pairs. Keep selection and odds separate."""
from robust_summary import *
import paired_view as pv
from collections import Counter
def pre():
    c=read('cold/testPi.csv');assert len(c)==136 and max(floats(c,'difference' if 'difference' in c[0] else 'max_diff'))<1.e-5
    runs=stack('cold/results/fit_*_?.csv');edges=stack('cold/results/bridge_*.csv')
    cases=read('cold/targets.csv');wanted={t['case'] for t in cases}
    live={(r['case'],r['rep']) for r in edges}
    runs=[r for r in runs if (r['case'],r['rep']) in live]
    assert {r['case'] for r in runs}>=wanted
    assert len(runs)==4*len(live)==len(edges)
    assert len(set(r['seed'] for r in runs))==len(runs)
    assert all(int(r['n_live'])>=500 for r in runs)
    assert min(int(r['n'])for r in edges)>=8192
    st=pv.analyze(edges,runs,'cold')
    params={(r['case'],r['model']):r for r in read('results/cold_params.csv')}
    visits=group(read('cold/visits.csv'),'key mode')
    index={r['case']:r for r in st}
    from cold_recovery_view import classify
    labels=classify(cases)
    out=[]
    for t in cases:
        c=t['case'];k=t['key']
        s=index[c];m=params[c,'0']
        mode='all' if 'all' in c.split('-') else 'standard'
        a,b=sorted(visits[k,mode],key=lambda x:x['body'])
        assert a['source_id']==t['a_id'] and b['source_id']==t['b_id']
        assert int(a['n'])==int(s['n_A']) and int(b['n'])==int(s['n_B'])
        label='blend' if k=='w30' else ('unreliable' if t['unreliable_B']=='true' else 'qualified' if t['alert'] else 'standard')
        flags=[z for z in ('B0','A0','AB_A','AB_B') if s['flag_'+z]]
        check=s['caution_B'] or abs(s['closure_selected'])>.2 or s['reps']<2
        if check:flags.append('check')
        x=dict(key=k,name=t['name'],companion=t['label_A'],status=label,alert=t['alert'],case=c,reps=s['reps'],A_id=t['a_id'],B_id=t['b_id'],
            n_A=a['n'],n_B=b['n'],nrv=s['nrv'],paired=s['paired'],s_B=b['sigma'],n_flag_A=a['n_flag'],n_flag_B=b['n_flag'],nccd_A=a['n_ccd'],nccd_B=b['n_ccd'],
            M_A=t['fiducial_A_solar'],M_B=t['fiducial_B_jupiter'],sep=t['sep'],sigma_dp=t['dp_sig'],screen_ratio=t['speed_ratio'],
            BF_B0=s['BF_B0'],BF_AB_A=s['BF_AB_A'],BF_A0=s['BF_A0'],BF_AB_B=s['BF_AB_B'],BF_mix=s['BF_mix'],ln_BA=s['ln_B0']-s['ln_A0'],
            shift=s['closure_selected'],caution_B=int(check),flags=' '.join(flags),
            pi=m['pi50'],sA=m['sA50'],sB=m['sB50'],rvj=m.get('rvJ50',''),
            alpha_nss=m.get('alpha_nss_at_mean',''),alpha331=m.get('alphaA_331',''),
            post_mB95=params[c,'B']['mB95'],prior_mB95=.001*100.**.95*float(t['fiducial_B_jupiter']),
            B_upper=params[c,'B']['B_max'],A_upper=params[c,'A']['A_max'])
        x.update(labels[k])
        out.append(x)
    summary('cold_index',out)
    print('Flags',Counter(r['status'] for r in out),Counter(r['flags']for r in out))
    print('Total',*[sum(int(y[z])for y in out)for z in ('n_A','n_B','nrv','paired')])
    for q in ('BF_B0','BF_AB_A','BF_A0'):
        a=sorted(out,key=lambda r:r[q])
        print(q,[(r['key'],round(r[q],4))for r in a[:3]+a[-4:]])
if __name__=='__main__':pre()
