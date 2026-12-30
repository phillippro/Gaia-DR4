"""Check a satellite integral from a low-model proposal against reverse
posterior simulations and direct nested fits. Each repetition uses its own
wide posterior. All ratios compare identical data and priors except for B.
"""
from robust_summary import *
def collect():
    data=[r for r in stack('tables/msum_*csv') if not r['tag'].startswith('test')]
    params=[r for r in stack('tables/mpar_*csv') if not r['tag'].startswith('test')]
    a=[];b=[];mix=[];runs=[];post=[]
    info='key case tag hd link law'
    pars=group(params,info+' rep')
    for k,t in sorted(group(data,info).items()):
        trials=group(t,'rep')
        if len(trials)<3:continue
        meta=dict(zip(info.split(),k));assess=[]
        for (r,),u in sorted(trials.items()):
            f,=[x for x in u if x['band']=='all']
            cells=[x for x in u if x['band']!='all']
            def num(v,k):return float(v[k])
            def tot(k):return sum(num(x,'prob')*num(x,k) for x in cells)
            assert len(set(x['band'] for x in u))==len(u)
            v=dict(meta,rep=r,N=int(f['n']),reverse=int(f['m']),seed=f['seed'],
                   forward=num(f,'IS'),bridge=num(f,'BF'),nested=exp(num(f,'nested')),
                   check=num(f,'norm'),earliest_seed=f['src'],latest_seed=f['src2'],
                   fess=num(f,'is_eff'),fpeak=num(f,'is_peak'),overlap=num(f,'overlap'),
                   tess=num(f,'r_ess'),split=num(f,'split'),nbins=len(cells))
            if len(cells)==6:
                assert abs(sum(floats(cells,'prob'))-1.)<1.e-7
                assert abs(sum(floats(cells,'reverse_mass'))-1.)<1.e-7
                v.update(forward_total=tot('IS'),bridge_total=tot('BF'),
                    peak_gap=max(abs(num(x,'prob')*num(x,'IS')/tot('IS')-num(x,'reverse_mass')) for x in cells),
                    norm_gap=abs(tot('IS')-v['forward']))
                assert v['norm_gap']<.002*max(v['forward'],1.)
            p=pars[k+(r,)]
            assert len(p)==9
            for x in p:
                key=x['method']
                factor=v['forward' if key=='forward' else 'bridge']
                z=dict(x,BF_proposal=factor*num(x,'ratio'))
                if key=='posterior':z['BF_proposal']=''
                post.append(z)
            runs.append(v);assess.append(v)
        row=meta.copy()
        join(row,assess,'forward bridge nested check forward_total bridge_total fess fpeak overlap tess split norm_gap peak_gap')
        row['N']=assess[0]['N'];row['reverse']=assess[0]['reverse'];row['repeats']=len(assess)
        row['forward_flag']=int(row['fpeak_hi']>.03 or row['fess_lo']<250. or
                      row['forward_hi']/row['forward_lo']>1.18 or max(abs(x['check']-1.) for x in assess)>.035)
        row['bridge_flag']=int(row['overlap_lo']<.1 or row['tess_lo']<250. or row['bridge_hi']/row['bridge_lo']>1.18 or
                      row.get('peak_gap_hi',1.)>.07 or abs(log(row['forward_mid']/row['bridge_mid']))>.12)
        a.append(row)
        for (band,),z in sorted(group(t,'band').items()):
            if band=='all':continue
            u=[dict(x,posterior=num(x,'prob')*num(x,'IS')/next(r['forward'] for r in assess if r['rep']==x['rep'])) for x in z]
            v=dict(meta,band=band,lo=z[0]['low'],hi=z[0]['high'],prior=z[0]['prob'],n=len(z))
            join(v,u,'IS BF is_eff is_peak f_ess r_ess overlap norm reverse_mass posterior')
            v['weak_forward']=int(v['n']!=len(assess) or v['is_eff_lo']<100. or v['is_peak_hi']>.05 or v['IS_hi']>v['IS_lo']*1.35)
            v['weak_bridge']=int(v['n']!=len(assess) or v['overlap_lo']<.10 or v['r_ess_lo']<100. or
                v['BF_hi']>v['BF_lo']*1.35 or abs(log(v['IS_mid']/v['BF_mid']))>.22)
            b.append(v)
    for k,t in sorted(group(post,info+' method prior').items()):
        row=dict(zip((info+' method prior').split(),k));row['nrep']=len(t)
        join(row,t,'BF_proposal new_peak new_ess mass05 mass50 mass95 mass99 P05 P50 P95 frac50 frac95 alpha50 alpha95 e50 K50 K95 focus near277')
        mix.append(row)
    for name,arr in [('moon_check_runs',runs),('moon_integral',a),('moon_fraction',b),('moon_parameters',mix)]:summary(name,arr)
    for u in a:print(u['key'],u['link'],*(round(u[k],4) for k in ('forward_mid','bridge_mid','nested_mid','forward_flag','bridge_flag')))
if __name__=='__main__':collect()
