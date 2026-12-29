"""Case summaries and direct comparisons of the two NEOWISE visits."""
from collections import defaultdict
from statistics import median
from catalog import OUT,HERE,read,write,CASES,HELD_PAIRS,FAMILIES

def summary(out=OUT):
    runs=read(out/'runs.csv')
    scores={(r['case'],r['family']):float(r['median_logZ']) for r in read(out/'comparison.csv')}
    params=defaultdict(dict)
    for name in ('parameters.csv','derived.csv'):
        for row in read(out/name):
            params[row['run']][row['name']]=float(row['q50'])
    data=read(HERE/'measurements.csv')
    pred=defaultdict(dict)
    for r in read(out/'predictions.csv.gz'):
        pred[r['run']][int(r['i'])]=float(r['q50'])
    pairs={}
    for b in ('W1','W2'):
        a,c=[i for i,r in enumerate(data) if r['channel']==b and 350<=float(r['day'])<=519]
        pairs[b]=(a,c)
    ir=[]
    for r in runs:
        k=r['run']
        if r['case']=='optical':continue
        x=dict(run=k,case=r['case'],family=r['family'])
        for b,(a,c) in pairs.items():
            x[b+'_observed']=float(data[c]['flux'])/float(data[a]['flux'])
            x[b+'_model']=pred[k][c]/pred[k][a]
        ir.append(x)
    result=[]
    for case in CASES:
        keys=[r['run'] for r in runs if r['case']==case and r['family']=='M3e']
        times=[params[k]['transitionDay'] for k in keys]
        if len(keys)!=3:raise ValueError((case,keys))
        x=dict(case=case)
        if case!='block':
            x['best']=max((m for c,m in scores if c==case),key=lambda m:scores[case,m])
            for m in ['M3','M4','M4c']:
                x['M3e_minus_'+m]=round(scores[case,'M3e']-scores[case,m],5)
        else:
            x.update(best='',M3e_minus_M3='',M3e_minus_M4='',M3e_minus_M4c='')
        x.update(day50=median(times),day_min=min(times),day_max=max(times))
        for name in ['lateEff_eff','eff610_eff245','width10_90','T430','T1200','bulk518']:
            x[name]=median(params[k][name] for k in keys)
        result.append(x)
    forecast=read(out/'forecast.csv')
    scored=[]
    for mode,m in HELD_PAIRS:
        group=[r for r in forecast if r['run'].startswith('hold_%d_%d_'%(mode,m))]
        if len(group)!=3:raise ValueError((mode,m))
        fam=group[0]['family']
        z=[float(r['med_abs_mag']) for r in group]
        x=dict(family=fam,description=FAMILIES[fam],median_error=median(z),min_error=min(z),max_error=max(z))
        for col in ['med_signed_mag','G_abs_mag','Ha_abs_mag','G_observed','G_q50','Ha_observed','Ha_q50']:
            x[col]=median(float(r[col]) for r in group)
        scored.append(x)
    return {'infrared_rise.csv':ir,'sensitivity.csv':result,'holdout_by_model.csv':scored}

if __name__=='__main__':
    for name,rows in summary().items():
        write(OUT/name,rows)
        print(name,len(rows))
