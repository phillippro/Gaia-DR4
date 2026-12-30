"""Conditional prediction of SOPHIE given all other data, with outer
motion and stellar-planet uncertainty propagated jointly. Evidence ratios
for the training observations have their own convergence requirements.
"""
from paired_view import *
from wide_profile_view import unique
def main(baseonly=False):
    obs=stack('extended/heldout/score_*.csv')
    tests=stack('extended/heldout/test_*.csv')
    unit=stack('extended/heldout_*csv')
    assert len(unit)==8
    records=[]
    for key,t in [('prior',unit),('sample',tests),('production',obs)]:
        d=dict(key=key,rows=len(t))
        for col in ['rv','branch','mix','err_rv','err_branch','err_quad','err_dense']:
            v=floats(t,col)
            if v:d[col]=max(v)
        print(d)
        assert max(d[k] for k in d if k not in ['key','rows','err_quad'])<3.e-5
        records.append(d)
    if not baseonly:summary('heldout_checks',records)
    assert len(tests)==64
    if baseonly:obs=[x for x in obs if '+' not in x['case']]
    assert len(obs)==(24 if baseonly else 64)*16
    P=unique(obs,'case rep model law lag')
    F=unique(stack('extended/anchored/fit_*.csv')+stack('extended/primary_intervals/fit_*.csv'),'case rep j')
    base=unique(read('results/anchor_summary.csv'),'case')
    Z={k:v for k,v in base.items()}
    if not baseonly:Z.update(unique(read('results/primary_bands.csv'),'case'))
    comparisons=[]
    for (c,r,model,s,lag),x in P.items():
        orig,_,tag=c.partition('+')
        assert abs(float(x['base'])-float(F[c,r,model]['logz']))<1.e-7
        if s=='bad200':
            assert float(x['prob_id1345530'])<=float(x['prob_any'])+1.e-8
            assert 0.<=float(x['prob_any'])<=1.+1.e-7
        if model!='1' or s in ('single','named'):continue
        q=[P[o,r,m,s,lag] for m,o in zip('0123',[orig,c,orig,c])]
        assert len(set(z['law'] for z in q))==1
        n,a,b,ab=floats(q,'ln_pred')
        e=Z[c,];B=base[orig,]
        L=dict(case=c,origin=orig,band=tag or 'full',source='CLS' if '-cls-' in orig else 'HIRES',
             rep=r,law=s,lag=lag,star_warn=e['host_warn'],moon_warn=e['moon_warn'],
             ln_A0=a-n,ln_AB_B=ab-b,ln_B0=b-n,ln_AB_A=ab-a,
             A0_train=float(e['A0']),B0_train=float(B['B0']),AB_A_train=float(e['AB_A']),
             posterior_ess=min(floats(q,'eff')),posterior_peak=max(floats(q,'largest')),
             quadrature=max(floats(q,'err_quad')),p_visit=min(floats(q,'prob_id1345530'),default=np.nan),
             mass_before=q[0]['mass0'],mass_after=q[0]['mass1'],below80=q[0]['substellar'])
        # Use the training ratio from independent evidence checks, not
        # the posterior predictive on the training sample itself.
        for k in ('A0','B0','AB_A'):
            L[k+'_updated']=L[k+'_train']*exp(L['ln_'+k])
        L['mix_updated']=(L['B0_updated']+L['A0_updated']*L['AB_A_updated'])/(1.+L['A0_updated'])
        if tag:
            L['A0_contribution']=float(e['share'])*L['A0_updated']
        L['weak']=int(L['posterior_ess']<100 or L['posterior_peak']>.05 or L['quadrature']>.005)
        assert abs(L['ln_A0']+L['ln_AB_A']-L['ln_AB_B']-L['ln_B0'])<1.e-8
        comparisons.append(L)
    selected=[];final=[]
    for (c,s,d),g in sorted(group(comparisons,'case law lag').items()):
        z=g[0]
        q={k:z[k] for k in 'case source band law lag star_warn moon_warn A0_train B0_train AB_A_train'.split()}
        q['n']=len(g)
        assert q['n']==(2 if z['band'] in ('G40','G241') else 3)
        join(q,g,'ln_A0 ln_AB_B ln_B0 ln_AB_A A0_updated B0_updated AB_A_updated mix_updated A0_contribution mass_before mass_after below80')
        join(q,g,'p_visit posterior_ess',[min],['min'])
        join(q,g,'quadrature posterior_peak weak',[max],['max'])
        q['pred_A0']=exp(q['ln_A0_mid'])
        q['warn_A']=int(q['weak_max'] or q['ln_A0_hi']-q['ln_A0_lo']>.35)
        q['warn_AB_B']=int(q['weak_max'] or q['ln_AB_B_hi']-q['ln_AB_B_lo']>.35)
        q['warn_moon']=int(q['weak_max'] or z['moon_warn']=='1' or q['ln_AB_A_hi']-q['ln_AB_A_lo']>.35)
        final.append(q)
        if s in ('bad200','all','trim','latest','slope') and float(d)==0.:
            selected.append(q)
            if s=='bad200':
                print(c,*[round(float(q[k]),4) for k in 'ln_A0_mid ln_A0_lo ln_A0_hi pred_A0 ln_AB_B_mid posterior_ess_min B0_updated_mid AB_A_updated_mid warn_moon'.split()])
    prefix='early_heldout' if baseonly else 'heldout'
    summary(prefix+'_runs',comparisons);summary(prefix+'_sensitivity',final);summary(prefix+'_summary',selected)
if __name__=='__main__':main('--base' in sys.argv)
