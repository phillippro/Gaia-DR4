"""Summaries of the final three-calibration scan, sample and forward simulation."""
from census import *
import json
def run():
    a=csvread(R/'gaia_hosts.csv')
    eff=csvread(R/'nonannual_efficiency.csv')
    for r,v in zip(a,eff):
        assert r['source_id']==v['source_id']
        r.update(v)
    h={r['host']:r for r in a}
    win=collections.defaultdict(list)
    for r in csvread(R/'window_check.csv'):win[r['host']].append(float(r['P_yr']))
    s={r['host']:r for r in csvread(R/'selection.csv')}
    c={r['host']:r for r in csvread(R/'noise_check.csv')}
    m={r['pl_name']:r for r in csvread('raw/nea.csv')}
    acc={z['source_id'] for j in (0,85,170,255) for z in csvread(RAW/('acc%d.csv'%j))}
    nss=collections.defaultdict(list)
    for j in (0,85,170,255):
        for z in csvread(RAW/('nss%d.csv'%j)):
            if float(z['period'])>180:nss[z['source_id']].append(z['solution_type']+' '+z['period'])
    targets=[]
    for o in csvread(R/'kepler_profiles.csv'):
        host=o['host'];w=h[host];u=s[host];v=c[host]
        assert w['flag']=='1'
        p=w['planet']
        i=float(m[p]['pl_orbincl'] or 'nan')
        i=min(i,180-i)
        diff=abs(i-float(o['folded_i_deg']))
        tag='annual warning' if int(w['annual_warning']) else 'unresolved trend'
        if int(w['curved']) and int(w['nonannual']):tag=o['review']
        low=min(win[host]) if win[host] else ''
        high=max(win[host]) if win[host] else ''
        if host=='TOI-1130':tag='period unstable across time windows'
        if host=='HD 39091':tag='bright benchmark'
        r=dict(host=host,source_id=w['source_id'],planet=p,lambda_deg=w['lambda_deg'],lambda_err_deg=w['err_deg'],
            primary=u['use'],exclusion=u['reason'],nonannual=w['nonannual'],after_acceleration=w['curved'],
            review=tag,window_P_min_yr=low,window_P_max_yr=high,p_motion=w['p_motion'],p_after_acc=w['p_after_acc'],BH_q=w['motion_bh_q'],
            p_with_half_shared=v['p_with_half_shared'],prior_shortlist=u['prior_shortlist'],
            main_NSS_acceleration=int(w['source_id'] in acc),main_NSS_long_orbits_days=' | '.join(nss[w['source_id']]),
            period_scan_yr=w['period_yr'],period_stability25=w['stability25'],**{k:o[k] for k in list(o)[8:]},
            inner_folded_i=i,nominal_min_tilt_deg=diff if host=='HD 39091' else '')
        targets.append(r)
    targets.sort(key=lambda r:(-int(r['nonannual']),-int(r['after_acceleration']),float(r['P_yr_max'])/float(r['P_yr_min']),r['host']))
    write(R/'targets.csv',targets)
    selection={n for n in s if int(s[n]['use'])}
    larger={n for n in selection if abs(float(s[n]['lambda_deg']))>30}
    groups={'all':set(h),'primary':selection,'larger':larger,'smaller':selection-larger}
    pool=[]
    for name in sorted(selection):
        r=h[name]
        if float(r['eff10'])<.8:continue
        pool.append({**{key:r[key] for key in ('host','source_id','planet','lambda_deg','err_deg','teff','G','dist_pc',
                'period_d','mass_in_mj','Nstar','Nplan','eff5','eff10','rec10','eff13','nonannual','flag','p_motion')},
                'prior_shortlist':s[name]['prior_shortlist'],'NSS_acceleration':int(r['source_id'] in acc)})
    write(R/'high_sensitivity.csv',pool)
    stats={};summary=[]
    inj=csvread(R/'nonannual_injections.csv')
    for lab,names in groups.items():
        hosts=[k for k in h.values() if k['host'] in names]
        ct=lambda k:sum(int(r[k]) for r in hosts)
        vals=lambda k:np.array([float(r[k]) for r in hosts])
        calc=lambda k:float(np.nanmean(vals(k)))
        f=[r for r in targets if r['host'] in names and int(r['nonannual'])]
        stats[lab]=dict(hosts=len(hosts),visits=int(sum(vals('N'))),pass_angle=ct('angle_ok'),flag=ct('flag'),
           nonannual=ct('nonannual'),beyond_acc=sum(int(r['after_acceleration'])for r in f),
           main_accel=sum(int(r['main_NSS_acceleration']) for r in f),prior=sum(int(r['prior_shortlist'])for r in f),
           near25=sum(int(r['upper_edge'])for r in f),bh05=sum(float(r['BH_q'])<=.05 for r in f),
           half_shared=sum(float(r['p_with_half_shared'])<=.01 for r in f),
           sim_null_0=calc('test_0'),sim_null_25=calc('test_25'),sim_null_50=calc('test_50'),
           median_baseline_yr=float(np.median(vals('span_yr'))),median_pair_cos=float(np.nanmedian(vals('pair_cosine'))),
           **{k:calc(k) for k in ['eff5','eff10','eff13','eff20','rec10']})
        grid=collections.defaultdict(lambda:np.zeros(3,dtype=int))
        for row in inj:
            if row['host'] in names:
                grid[float(row['mass_mj']),float(row['period_center_yr'])]+=np.array([int(row[n]) for n in ['n','flagged','period_recovered']])
        stats[lab]['valid_injections']=int(sum(x[0] for x in grid.values()))
        for (mass,per),(n,nf,nr) in sorted(grid.items()):
            summary.append(dict(sample=lab,mass_mj=mass,period_center_yr=per,n=n,flagged=nf,period_recovered=nr,
                fraction_flagged=nf/n,fraction_recovered=nr/n))
        for mass in [1,3,5,10,13]:
            n,nf,nr=grid[mass,2]+grid[mass,4]
            stats[lab]['combined_%dMj'%mass]=[nf/n,nr/n]
    write(R/'sensitivity_summary.csv',summary)
    print(json.dumps(stats['all'],indent=1));print(json.dumps(stats['primary'],indent=1))
    print('strongest fits')
    for t in targets[:5]:print(*(t[k] for k in ['host','primary','review','nominal_min_tilt_deg','dark_Mj','dark_Mj_min','dark_Mj_max']))
    print('excluded',collections.Counter(r['reason'] for r in s.values() if not int(r['use'])))
    print('primary larger',[(r['host'],r['lambda_deg']) for r in targets if r['host'] in larger and int(r['nonannual'])])
    print('primary smaller',[(r['host'],r['lambda_deg']) for r in targets if r['host'] in selection-larger and int(r['nonannual'])])
    (R/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__':run()
