"""Withheld absolute sky series. Temperatures, trials and independent
refits are never counted as independent observations. Use triplicate
scores as a numerical sensitivity, taking the median for display.
"""
from robust_summary import *
from statistics import mean
keys='hd model origin'
tail=('chi','peak','fixed','annual','p500','long')
def check(a):
    assert int(a['trials'])==8192 and int(a['training'])==4096 and int(a['grid'])>250
    assert int(a['nrows'])-int(a['rank'])==(6 if a['parallax']=='free' else 5)
    assert float(a['error'])<1.e-3
    assert len({a[k]for k in ['fit','fit1','fit2']})==3
    for k in tail:
        p=float(a[k+'_tail'])*8193.-1.
        assert -1.e-7<p<8192.001 and abs(round(p)-p)<1.e-6
        assert (float(a[k])>=float(a[k+'_cut']))==(p<=81) or 80<p<84
    if a['model']=='0' and a['parallax']=='free':assert float(a['chi0'])>=0.
def aggregate(data,part):
    names=keys+' prior_mas parallax'
    out=[]
    for k,g in sorted(group(data,names).items()):
        for v in g:check(v)
        assert len(g)==len(set(a['rep']for a in g))<=3
        if not part:assert len(g)==3
        a=dict(zip(names.split(),k))
        a.update(runs=len(g),source_id=g[0]['source_id'],n=int(g[0]['nrows']),rank=int(g[0]['rank']),
                 trials=g[0]['trials'],grid=g[0]['grid'],min_unique=min(floats(g,'n_min')))
        join(a,g,'chi0 null_norm ndyn mean_sim eff best_P best_alpha plx05 plx50 plx95 mass50 obs_rms total_rms c_rms wide_rms residual_rms orb_chi orb_diff orb_inter')
        same=max(floats(g,'best_P'))-min(floats(g,'best_P'))<.005
        a['same_peak']=int(same)
        if same:a['peak_period']=a['best_P_mid']
        for t in tail:
            join(a,g,t+' '+t+'_tail '+t+'_cut')
            a[t+'_sensitivity']=a[t+'_tail_hi']-a[t+'_tail_lo']
        a.update(unstable=int(len(g)<3 or max(a[k+'_sensitivity'] for k in ('peak','chi'))>.1 or a['min_unique']<200),
                 high_power=int(a['peak_tail_hi']<=.01),excess=int(a['chi_tail_hi']<=.01))
        out.append(a)
    return out
def fits(data,prefix):
    runs=[]
    for v in data:assert max(abs(float(v[k]))for k in ('unseen','check','jac'))<.0002
    for (hd,),g in sorted(group([x for x in data if x.get('logZ','')],'key').items()):
        a=dict(hd=hd,n=len(g))
        join(a,g,'logZ ess err check jac unseen')
        runs.append(a)
    summary(prefix+'_fits',data)
    summary(prefix+'_checks',runs)
def run(part):
    prefix='partial_held_gaia' if part else 'held_gaia'
    base=stack('tables/predbase_*.csv')
    verify=stack('tables/pbasecheck_*.csv')
    s=stack('tables/holdGaia_*scores.csv')
    raw=stack('tables/holdGaia_*curve.csv')
    groups=group(raw,keys+' rep')
    if not part:
        assert len(s)==17*3*4 and len(groups)==51
        assert len(verify)==7 and len(base)==21
    fits(verify+base,prefix)
    agg=aggregate(s,part)
    c=[];flags=[]
    for k,g in sorted(group(raw,keys+' transit').items()):
        assert len(g)==len(set(x['rep']for x in g))<=3
        if not part:assert len(g)==3
        row=dict(zip((keys+' transit').split(),k))
        for v in g:
            assert abs(float(v['mean'])-float(v['wide'])-float(v['known_c'])-float(v['extra']))<1.e-7
            assert abs(float(v['mean'])-float(v['data'])+float(v['resid']))<1.e-7
            if v['model'] in ('0','2'):assert abs(float(v['extra']))<1.e-7
        for j in ('time','data','err','s','c','orbit_cat'):
            b=floats(g,j)
            if b:assert max(b)-min(b)<1.e-9
            row[j]=g[0][j]
        for j in ('mean','resid','model_sd','wide','known_c','extra','q025','q16','q84','q975'):
            row[j]=median(floats(g,j))
        row.update(out95=int(not row['q025']<=float(row['data'])<=row['q975']),runs=len(g))
        c.append(row)
    for k,g in sorted(group(c,keys).items()):
        a,=[v for v in agg if all(v[f]==x for f,x in zip(keys.split(),k)) and v['parallax']=='free' and float(v['prior_mas'])==.03]
        assert len(g)==a['n']
        u=[v for v in agg if all(v[f]==x for f,x in zip(keys.split(),k))]
        info={f:a[f] for f in keys.split()}
        info.update(n=a['n'],cover=1.-mean(r['out95']for r in g),
           mismatch=max(abs(float(r['resid'])) for r in g),chi=a['chi_mid'],rank=a['rank'],P=a.get('peak_period',''),
           chi_null=a['chi0_mid'],p_chi=a['chi_tail_mid'],p_peak=a['peak_tail_mid'],grid=a['grid'],
           p277=a['fixed_tail_mid'],p500=a['p500_tail_mid'],p470_540=a['long_tail_mid'],
           obs=a['obs_rms_mid'],after=a['residual_rms_mid'],wide=a['wide_rms_mid'],known=a['c_rms_mid'],
           flag=a['unstable'],p_peak_min=min(x['peak_tail_lo']for x in u),
           p_peak_max=max(x['peak_tail_hi']for x in u),p_chi_min=min(x['chi_tail_lo']for x in u))
        flags.append(info)
    if not part:assert len(agg)==68 and len(flags)==17
    summary(prefix+'_runs',s);summary(prefix+'_sensitivity',agg)
    summary(prefix+'_curves',sorted(c,key=lambda a:(a['hd'],a['model'],float(a['time']))))
    summary(prefix,flags)
if __name__=='__main__':run('--part'in sys.argv)

