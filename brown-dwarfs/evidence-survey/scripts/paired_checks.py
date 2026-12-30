"""Assemble validation and sensitivity results from the paired-component survey."""
from robust_summary import *
import numpy as np
from cell_view import check
P='paired/'
def checks():
    img=stack(P+'results/withheld_*.csv')
    out=[];keys='key case j cam mjd'
    for g,a in group(img,keys).items():
        assert len({x['rep'] for x in a})==len(a)
        u=dict(zip(keys.split(),g));u.update(model=['0','A','B','AB'][int(u.pop('j'))],n=len(a))
        for key in ['use','source','sep','pa','err_r','err_t']:u[key]=a[0][key]
        join(u,a,'sep05 sep50 sep95 pa05 pa50 pa95 east50 north50 separation zmean radius2 radius3 log_density',[median],[''])
        join(u,a,'density_ess',[min],['']);join(u,a,'largest',[max],[''])
        u.update(stable_density=int(u['n']>=2 and u['density_ess']>=50 and u['largest']<.08))
        out.append(u)
    summary('paired_imaging',out)
    ref=[r for r in stack(P+'geometry/null_*.csv') if 'local' not in r['setting']]
    counts=[r for r in stack(P+'geometry/bands_*.csv') if 'local' not in r['setting']]
    peaks=stack(P+'geometry/limits_*.csv')
    a={};names={r['key']:r['name'] for r in read(P+'targets.csv')}
    for r in peaks:
        if r['source']=='max':a[r['key'],r['setting'],r['body']]=r
    geometry=[];power=[];t='key setting'
    for pair,x in group(ref,t).items():
        key,c=pair
        assert len(x)==4
        baseline=next(r for r in x if r['law']=='normal')
        for label in ['A','B']:
            r=dict(key=key,name=names[key],body=label,setting=c)
            d=a[key,c,label]
            fields='period delta alpha q_circular q_lower_gain maximum_alpha maximum_gain signal_cannot_reach'
            r.update({k:d[k] for k in fields.split()})
            r.update(period_grid=baseline['P'+label],grid_gain=baseline['d'+label],
                n=baseline['n'+label],ndof=baseline['dof'],jitter=baseline['j'+label],
                M=baseline['M'+label],n_null=baseline['n'],test_error=baseline['err'])
            for g in x:
                if g['law']=='planet':
                    if label=='B':
                        r['p_with_A']=g['p_Bonly'];r['false_with_A']=g['false_B_normal']
                    continue
                for k,v in [('p_',g['p_'+label]),('one_',g['p_'+label+'only']),('cut_',g['any99']),('false_',g['validation_any'])]:
                    r[k+g['law']]=float(v)
            r['max_p']=max(r['p_'+k] for k in ('normal','sign','block3'))
            geometry.append(r)
        band=[b for b in counts if (b['key'],b['setting'])==pair]
        assert len(band)==18
        for (low,),v in group(band,'lo').items():
            v=sorted(v,key=lambda z:float(z['q']));r=dict(key=key,name=names[key],setting=c,low=low,high=v[0]['hi'],n=v[0]['n'],MB=baseline['MB'])
            for rate in ['site','period','planet_period','sign_period','forced_host']:
                for threshold in [.5,.9]:
                    # A grid point only. No interpolation in a sparse grid
                    # and no extrapolation past the mass prior.
                    y=[float(b['q']) for b in v if float(b[rate])>=threshold and float(b['q'])<=.1]
                    z=rate+str(round(threshold*100))
                    r[z]=min(y) if y else ''
                r['q03_'+rate]=next(b[rate] for b in v if float(b['q'])==.03)
                r['q10_'+rate]=next(b[rate] for b in v if float(b['q'])==.10)
            power.append(r)
    assert len(ref)==168 and len(geometry)==84 and len(counts)==756
    summary('paired_falsealarms',geometry);summary('paired_nulls',ref)
    summary('paired_recovery',counts);summary('paired_power',power)
    summary('paired_ephemerides',stack(P+'geometry/nss_control_*.csv'))
    summary('paired_physical',peaks)
def cells():
    zz=stack(P+'regions/cells_*.csv')
    keys='case key label section p0 p1 q0 q1'
    ans=[]
    for g,x in group(zz,keys).items():
        row=dict(zip(keys.split(),g));row['n']=len(x)
        join(row,x,'m95 q95 post alpha95 lnBF forward')
        join(row,x,'m16 m50 m84 q16 q50 q84 alpha16 alpha50 alpha84',[median],[''])
        join(row,x,'eff_parent eff_rev ess_posterior overlap npositive nrev',[min],[''])
        join(row,x,'high_parent high_rev gap half',[max],[''])
        for d in x:
            if d['section']=='full':d['gap']=0.
        row['accepted']=sum(check(d) for d in x)
        if 'lnBF_mid' in row:
            for k in ('mid','lo','hi'):row['BF_'+k]=exp(row['lnBF_'+k])
        row['stable']=int(len(x)>=2 and row['accepted']==len(x) and row['lnBF_hi']-row['lnBF_lo']<.7)
        row['posterior_ok']=int(len(x)>=2 and len(floats(x,'ess_posterior'))==len(x) and row['ess_posterior']>=100)
        ans.append(row)
    summary('paired_regions',ans)
    chk=stack(P+'regions/valid_*.csv')
    summary('paired_region_checks',chk)
    base=[u for u in ans if u['section']=='full']
    core=read('results/paired_odds.csv')
    for row in base:
        a=next(r for r in core if r['case']==row['case'])
        row['ref']=float(a['ln_'+row['label']])
        row['delta_ref']=row['lnBF_mid']-row['ref']
    summary('paired_region_full',base)
def restricted():
    values=stack(P+'restricted/b_*.csv')
    if not values:return
    raw={ (r['case'],r['j'],r['rep']):r for r in stack(P+'restricted/fit_*.csv')}
    results=[];keys='case region label'
    for key,x in group(values,keys).items():
        row=dict(zip(keys.split(),key));row.update(n=len(x),**{k:x[0][k] for k in 'p0 p1 q0 q1 volume'.split()})
        samples=[raw[row['case']+'_'+row['region'],'2' if row['label']=='B0' else '3',r['rep']] for r in x]
        join(row,x,'lnBF forward nested')
        join(row,x,'eff_parent eff_rev ess_posterior overlap forward_eff',[min],[''])
        join(row,x,'high_parent high_rev forward_max half forward_half',[max],[''])
        join(row,samples,'mB50 mB95 fracB50 fracB95 PB50',[median],[''])
        row.update(BF=exp(row['lnBF_mid']),BFlo=exp(row['lnBF_lo']),BFhi=exp(row['lnBF_hi']),
                   gap_ns=max(abs(float(t['lnBF'])-float(t['nested'])) for t in x),
                   gap_forward=max(abs(float(t['lnBF'])-float(t['forward'])) for t in x))
        row.update(reliable=int(len(x)>=2 and row['eff_parent']>=50 and row['eff_rev']>=50 and max(row['high_parent'],row['high_rev'])<=.08
               and row['half']<.55 and row['lnBF_hi']-row['lnBF_lo']<.70 and row['gap_forward']<.65 and row['forward_eff']>=50))
        results.append(row)
    summary('g210_regions',results)
    # Integrate exact prior partitions at fixed primary model.
    keys='case label';verify=[]
    for (case,label),arr in group(results,keys).items():
        v={e['region']:e for e in arr}
        for parent,parts in [('long',['low','mid','large']),('allbig',['fast','inter','large'])]:
            if any(n not in v for n in parts+[parent]):continue
            q=v[parent];x=[v[n] for n in parts];m=sum(float(h['volume']) for h in x)
            assert abs(m-float(q['volume']))<1.e-7
            u=sum(float(h['volume'])*h['BF'] for h in x)/m
            verify.append(dict(case=case,label=label,region=parent,BF=q['BF'],weighted=u,gap=log(u)-q['lnBF_mid'],
                   reliable=int(all(h['reliable'] for h in x+[q]))))
    summary('g210_integration',verify)
if __name__=='__main__':
    checks();cells();restricted()

