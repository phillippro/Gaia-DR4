"""Summarize restricted-prior and posterior mass comparisons.

Each repeat has a new orbit sample. Quantiles in a row are the medians
of corresponding posterior quantiles across the runs. Inter-run extrema
are measures of numerical variability. All amplitudes here are in mas.
"""
from robust_summary import *
from itertools import product

def check(row):
    if row.get('lnBF','')=='':return False
    return (min(float(row[k]) for k in ('eff_parent','eff_rev','ess_posterior'))>=50 and
            max(float(row[k]) for k in ('high_parent','high_rev'))<=.08 and
            float(row.get('half') or 'inf')<.55 and float(row['gap'])<.8)
def full():
    a=stack('tables/rcell_*.csv');b=stack('tables/rcheck_*.csv')
    key='key case label section day0 day1 q0 q1'
    out=[]
    for g,x in group(a,key).items():
        tag,c,link,region,*_=g
        assert len(set(e['rep'] for e in x))==len(x)
        r=dict(zip(key.split(),g))
        r.update(n=len(x),target={'lu':'Luhman 16','first':'HD 13724','three':'HD 13724','all':'HD 13724',
                    'cal':'HD 4747'}.get(tag,'HD 206893'),side=x[0]['side'])
        join(r,x,'m95 q95 post amp95 p95 lnBF')
        join(r,x,'m16 m50 m84 q16 q50 q84 p16 p50 p84 amp16 amp50 amp84',[median],[''])
        join(r,x,'eff_parent eff_rev ess_posterior overlap npositive nrev',[min],[''])
        join(r,x,'high_parent high_rev gap half',[max],[''])
        r.update(computable=int(bool(x[0].get('prior',''))),n_good=sum(map(check,x)))
        if 'lnBF_mid' in r:
            r.update(BF=exp(r['lnBF_mid']),BF_lo=exp(r['lnBF_lo']),BF_hi=exp(r['lnBF_hi']))
        r['stable']=int(len(x)>=2 and r['n_good']==len(x) and r['lnBF_hi']-r['lnBF_lo']<.7)
        r['posterior_ok']=int(len(x)>=2 and len(floats(x,'ess_posterior'))==len(x) and r['ess_posterior']>=100)
        out.append(r)
    summary('region_odds',out)
    # Reconcile all unrestricted ratios against a lower-resolution run
    # that uses independent sampling and resamples both endpoints.
    t=read('results/twin_runs.csv');m=read('results/map_routes.csv')
    compare=[]
    for g,x in group(b,'key case label').items():
        tag,c,link=g
        by={r['rep']:r for r in (t if tag=='lu' else m)
            if r['case']==c and (tag=='lu' or r['key']==tag)}
        if not by:continue
        z=dict(key=tag,case=c,label=link,n=len(x))
        assert len(set(y['rep'] for y in x))==len(x)
        err=[];check0=[]
        for r in x:
            low=float(by[r['rep']][('bridge_' if tag=='lu' else 'ln_')+link])
            err.append(float(r['lnBF'])-low)
            check0.append(abs(float(r['discrepancy'])))
        z.update(displacement=max(map(abs,err)),shift=median(err),partition=max(check0),partition_typical=median(check0))
        join(z,x,'lost_mass missing',[max],[''])
        join(z,x,'overlap',[min],[''])
        z['warning']=int(z['displacement']>.55 or z['partition']>.5 or z['lost_mass']>.005 or z['overlap']<.025)
        compare.append(z)
    summary('region_checks',compare)
    # Include the earlier wide systems for the same physical fraction
    # intervals, but never combine overlapping fits.
    survey=[]
    nm={r['id']:r['name'] for r in read('results/all_targets.csv')}
    for r in read('results/relative_mass.csv'):
        if r['cell']!='fraction':continue
        if r['case']!='default' and (r['hd'],r['case']) not in [('190406','season'),('206893','newseason')]:continue
        code=r['hd'];wide=r['case']=='default'
        survey.append(dict(source='wide',target=nm[code],case=r['case'],link='AB_A' if r['baseline']=='1' else 'B0',host='B',
                 q0=r['lowF'],q1=r['highF'],BF=r['BF'],n=r['n'],screen='earlier',stable=r['supported'],
                 from_day=r['lowP'],to_day=r['highP'],restricted=r['safe_mid'],selection='wide' if wide else 'calibration',
                 median_m=r['m50_mid'],p95_m=r['m95_mid']))
    for r in out:
        if r['section']!='fraction':continue
        survey.append(dict(source='twins' if r['key']=='lu' else 'field',target=r['target'],
            case=r['key']+' '+r['case'],link=r['label'],host=r['side'],q0=r['q0'],q1=r['q1'],
            BF=r.get('BF',''),n=r['n'],screen='region',stable=r['stable'],from_day=r['day0'],to_day=r['day1'],
            restricted='na' if r['key']=='lu' else 1,selection='reanalysis',
            median_m=r.get('m50',''),p95_m=r.get('m95_mid','')))
    summary('mass_fractions',survey)

def tails():
    q=stack('twins/tailedge_*.csv')
    if not q:return
    out=[]
    for g,x in group(q,'case side j k qmin').items():
        c,side,a,b,qmin=g
        r=dict(case=c,side=side,j=a,k=b,qmin=qmin,n=len(x))
        assert len({z['rep'] for z in x})==len(x)
        join(r,x,'ln_direct ln_bar ln_predicted step')
        join(r,x,'overlap ess eff_fwd eff_rev tail_ess',[min],[''])
        join(r,x,'peak_fwd peak_rev split',[max],[''])
        if 'ln_bar_mid' in r:
            r['BF']=exp(r['ln_bar_mid'])
            r['check_direct']=max(abs(float(z['ln_direct'])-float(z['ln_bar'])) for z in x if z.get('ln_bar'))
            r['stable']=int(len(floats(x,'ln_bar'))==len(x) and len(x)>=2 and
                min(r['eff_fwd'],r['eff_rev'])>=50 and max(r['peak_fwd'],r['peak_rev'])<.08 and
                r.get('split',999.)<.55 and r['ln_bar_hi']-r['ln_bar_lo']<.7)
        else:r['stable']=0
        out.append(r)
    summary('twin_restricted',out)
    # Occupancy is meaningful when the broader fit provides actual
    # posterior samples in the tail. Use it to check the slope with q.
    routes=[]
    for g,x in group(q,'case side j k rep').items():
        c,side,a,b,rep=g
        prior_bar=None
        for z in sorted(x,key=lambda r:float(r['qmin'])):
            w=dict(case=c,side=side,j=a,k=b,rep=rep,q=z['qmin'],previous=z['previous'],
                   conditional=z.get('step',''),tail_ess=z.get('tail_ess',''),ln_bar=z.get('ln_bar',''))
            if prior_bar is not None and z.get('step','') and z.get('ln_bar',''):
                w['route_error']=float(z['ln_bar'])-prior_bar-float(z['step'])
            routes.append(w);prior_bar=float(z['ln_bar']) if z.get('ln_bar','') else None
    summary('twin_restricted_checks',routes)
if __name__=='__main__':full();tails()

