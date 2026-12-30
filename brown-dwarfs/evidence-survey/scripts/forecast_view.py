"""G 239−25 A. Conditional circular forecasts between observatories.
Do not multiply odds from the two Keck reductions or the alternate bands.
"""
from robust_summary import *
from wide_profile_view import unique
def run():
    a=stack('extended/forecasts/keck_*.csv')
    b=stack('extended/forecasts_fine/keck_*.csv')
    key='origin test band day_shift prior_sigma'
    assert len(a)==len(b)==162
    coarse=unique(a,key)
    fine=unique(b,key)
    assert set(coarse)==set(fine)
    results=[];prior=[];checks=[]
    for tags,x in sorted(fine.items()):
        ref=coarse[tags]
        z=dict(zip(key.split(),tags))
        assert int(ref['ngrid'])==88 and int(x['ngrid'])==144
        assert int(ref['freqs'])*2==int(x['freqs'])
        assert abs(float(x['ln_both'])-float(x['ln_keck'])-float(x['ln_sophie_given_keck']))<1.e-10
        for k in ('ln_keck','ln_sophie','ln_both','ln_sophie_given_keck','ln_coherent_vs_separate'):
            delta=abs(float(ref[k])-float(x[k]))
            assert abs(float(x['err_'+k])-delta)<1.e-9
            z[k]=delta
        z['other_method']=max(float(ref['error']),float(x['error']))
        checks.append(z)
        u={k:y for k,y in x.items() if not (k.startswith('err_') or k=='error')}
        u.update(pred_ratio=exp(float(x['ln_sophie_given_keck'])),coherent_ratio=exp(float(x['ln_coherent_vs_separate'])),
                 ln_error=z['ln_sophie_given_keck'])
        results.append(u)
        if float(x['prior_sigma'])==10. and float(x['day_shift'])==0.:prior.append(u)
    assert len(prior)==72
    assert max(floats(checks,'other_method'))<1.e-6
    print('max differences',[(k,max(floats(checks,k)))for k in checks[0] if k.startswith('ln')])
    assert max(floats(checks,'ln_sophie_given_keck'))<.002
    summary('forecast_tests',checks)
    summary('forecast_sensitivity',results)
    summary('forecast_summary',prior)
    for r in prior:
        if r['band']=='b1':print(r['origin'],r['test'],round(float(r['ln_sophie_given_keck']),4))
if __name__=='__main__':run()
