"""Separate checks using Gaia archive RV-constrained fits and approximate published angles."""
from common import *
from ranks import test,lorho,summarize,Z84
def main():
    j=build_joint();a={r['host']:r for r in j}
    fetch=meta()
    hosts=by(C/'shortlist.csv')
    archive=read(C/'rv_entries.csv')
    mixed=[];rows=[];results=[]
    for h,s in hosts.items():
        f=fetch(h)
        bound=s['Dai_fig1_min_tilt_deg']
        if bound and h!='TOI-1130':
            mixed.append(dict(host=h,inner=f['inner'],abs_lambda=f['abs_lambda'],dai_min_label=bound,
                 new_host=int(h not in a),benchmark=int(h in ['55 Cnc','HD 39091']),source='Dai et al. (2026) Fig 1'))
        # Restricted to one most distant period per host from the constrained
        # tables, excluding combined alternatives and duplicate orbital slots.
        fit=[x for x in archive if x['host']==h and int(x['passes_outer_screen']) and x['table'].startswith('rv_constrained')]
        if not fit:continue
        b=max(fit,key=lambda q:float(q['period_d']))
        assert b['source_id']==f['source_id']
        items=[k for k in read(Path('../inputs')/(b['table']+'.csv')) if k['source_id']==b['source_id'] and k['solution_type']==b['model']]
        suffix='' if 'single' in b['table'] else b['slot']
        t,=[r for r in items if r['period'+suffix] and abs(float(r['period'+suffix])-float(b['period_d']))<.001]
        ang=float(b['i_deg']);assert abs(np.rad2deg(float(t['inclination'+suffix]))-ang)<.0001
        ratio=float(t['semi_major_axis'+suffix])/float(t['a0_rv'+suffix]) if t['a0_rv'+suffix] and float(t['a0_rv'+suffix])>0 else ''
        rows.append({**f,'archive_model':b['model'],'archive_period_days':b['period_d'],'archive_i':ang,
          'archive_i_lo':float(b['i_minus_deg']),'archive_i_hi':float(b['i_plus_deg']),
          'archived_a_over_rv_scale':ratio,'lower_point':amin(f['in_i'],ang),
          'joint_minimum':a[h]['tilt_min'] if h in a else ''})
    assert len(rows)==18 and len(mixed)==7
    rng=np.random.default_rng(6101228)
    def score(label,x,y):results.append(dict(scope=label,**test(x,y)))
    xx=col(rows,'abs_lambda')
    score('archive_point_inclinations',xx,col(rows,'lower_point'))
    z=lambda:rng.normal(size=(30000,len(rows)))/Z84
    xi=half(z(),col(rows,'in_lo'),col(rows,'in_i'),col(rows,'in_hi'))
    xo=half(z(),col(rows,'archive_i_lo'),col(rows,'archive_i'),col(rows,'archive_i_hi'))
    t=amin(np.clip(xi,0,180),np.clip(xo,0,180))
    for r,(lo,m,hi) in zip(rows,np.quantile(t,[.16,.5,.84],axis=0).T):
        r.update(delta_q16=lo,delta_median=m,delta_q84=hi)
    score('archive_approximate_minimum',xx,col(rows,'delta_median'))
    write('archive_check.csv',rows)
    write('dai_matched.csv',mixed)
    add=[r for r in mixed if int(r['new_host'])]
    assert {r['host'] for r in add}=={'HD 191939','TOI-677','TOI-778'}
    for sample,label in [(mixed,'Dai_same_planet'),(add,'B2_plus_other_Dai')]:
        for mode in ('tie','677_low','778_low'):
            def val(r):
                if r['dai_min_label']!='<1':return float(r['dai_min_label'])
                if mode=='tie':return .5
                return .25 if r['host'].endswith(mode[:3]) else .75
            xy=[(r['abs_lambda'],val(r)) for r in sample]
            if sample is add:xy+=[(r['abs_lambda'],r['tilt_min'])for r in j]
            score(label+'_'+mode,*zip(*xy))
    # Only three same-inner-planet true-obliquity point estimates, including a disputed one.
    psi={}
    for f in read(C/'angle_measurements.csv'):
        h=f['host']
        if h not in a or f['catalogue']!='NASA PS' or not f['psi_deg'] or f['object']!=a[h]['inner']:continue
        psi[h]=dict(host=h,inner=f['object'],psi=float(f['psi_deg']),psi_lo=f['minus_psi'],psi_hi=f['plus_psi'],
           minimum=a[h]['tilt_min'],ref=f['reference'],note='Zhang et al. 2024 report psi under 33.5 deg at two sigma' if h=='HD 118203' else '')
    assert len(psi)==3
    write('true_spin_angles.csv',psi.values())
    score('three_catalog_psi_values',col(list(psi.values()),'psi'),col(list(psi.values()),'minimum'))
    write('secondary_tests.csv',results)
    for row in results:print(row['scope'],row['n'],row['rho'],row['p_two_sided'])
if __name__=='__main__':main()
