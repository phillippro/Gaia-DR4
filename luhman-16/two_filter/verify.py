"""Offline consistency tests on the derived tables, using the standard library."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path

DIR = Path(__file__).resolve().parent
MODELS = ('joint','drift','rho50','combined','clean','independent')
VISITS = tuple(f'omit{i:02d}' for i in range(1,13))
LAWS = ('grouped','mixture')
MASS = .179275


def require(ok,description):
    if not ok:
        raise ValueError(description)


def close(actual,expected,atol=2.e-8):
    require(math.isclose(float(actual),float(expected),abs_tol=atol,rel_tol=atol),
            f'{actual} differs from {expected}')


def read(folder,name):
    with (folder/(name+'.tsv')).open(encoding='utf-8') as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    require(rows and all(None not in r and None not in r.values() for r in rows),name)
    return rows


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_p(row):
    n,k = int(row['n']),int(row['weak'])
    require(0<=k<n,'Simulation count')
    close(row['p_weak'],(1+k)/(1+n))
    # At the one-sided Clopper-Pearson upper endpoint P_binom(X<=k)=.05.
    p = float(row['upper95'])
    logterm = (math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
               +k*math.log(p)+(n-k)*math.log1p(-p))
    prob = term = math.exp(logterm)
    for j in range(k,0,-1):
        term *= j/(n-j+1)*(1-p)/p
        prob += term
    close(prob,.05,2.e-7)
    require(int(row['passes'])==int(p<.05),'Incorrect comparison with 5%')


def key(r):
    return r['variant'],r['law'],r['host']


def detections(r):
    detected = int(r['blind_detect'])
    require(detected==sum(int(r[k]) for k in ('wrong_host','alias','recovered')),
            'Blind recovery accounting')
    require(0<=detected<=int(r['n']),'Blind detection count')
    require(0<=int(r['host_detect'])<=int(r['target_detect'])<=int(r['n']),
            'Target detection count')


def recompute(rows,col):
    # Last upward crossing of the empirical 95% curve, in integer counts.
    upper = None
    for r in reversed(rows):
        value,n,k = float(r['mass_mj']),int(r['n']),int(r[col])
        if 20*k<19*n:
            if upper is None:
                return None
            x,y = upper
            return value+(x-value)*(.95-k/n)/(y-k/n)
        upper = value,k/n
    return None


def check_main(folder,doc):
    require(set(doc['fits'])==set(doc['configs'])==set(MODELS+VISITS),'Variants')
    close(doc['target_d'],214.48)
    close(doc['mass_mj'],MASS)
    cd = doc['configs']['joint']
    for name,sha in cd['source'].items():
        require(checksum(DIR/name)==sha,'Fitting source changed: '+name)
    parent = json.loads((DIR.parent/'refit/results/summary.json').read_text())
    for v,cfg in doc['configs'].items():
        o = doc['fits'][v]
        require(cfg['source']==cd['source'] and cfg['inputs']==o['input_sha'],'Manifest mismatch')
        require(cfg['variant']==v and cfg['keep']==8 and cfg['seed']==cd['seed'],'Configuration')
        expected = 'clean' if v=='clean' else 'primary'
        require(set(cfg['inputs'].values())=={parent['setup'][k]['input_sha256']
                                              for k in [expected,'f606']},'Input mismatch')
        require(o['n_gaia']==(106 if v=='clean' else 155),'Gaia duplication')
        require(o['n_visits']==(11 if v in VISITS else 12),'HST visit count')
        require(o['n_exposures']==3*o['n_visits'] and o['maximum_days_between_filters']<.1,
                'HST pairs')
        if v!='clean':
            require(o['n_ccd']==1360 and o['n_pairs']==70 and o['gaia_sequences']==46,'Sampling')
        q = o['null']
        for i,h in enumerate('AB'):
            close(2*(o[h]['log_likelihood']-q['log_likelihood']),o['fixed'][i])
            m = q['mass_mj'][i]
            alpha = q['parameters']['plx']*((214.48/365.25)**2*m/1047.35)**(1/3)*MASS/m
            close(alpha,q['alpha_mas'][i])
        close(o['peak_gain'],2*(o['winner']['log_likelihood']-q['log_likelihood']))
        require(all(x>=0 for x in q['noise_mas'].values()),'Negative jitter')
    expected_audit = {}
    for v,cfg in doc['configs'].items():
        for kind,count in cfg['counts'].items():
            for h in ('-' if kind in ('null','holdout') else 'AB'):
                for law in LAWS:
                    expected_audit[v,law,h,kind] = count*(len(cfg['masses']) if kind=='grid' else 1)
    inj,null,models = 0,0,0
    for r in read(folder,'audit'):
        v,law,h = key(r)
        n = int(r['draws'])
        require(n==expected_audit.pop((v,law,h,r['stage'])),'Incomplete draw count')
        models_here = n*(35 if h=='-' and v in MODELS else 19)
        require(int(r['profiled_models'])==models_here,'Model count')
        require(0<int(r['max_iterations'])<40000 and 1<=int(r['max_rank'])<=8,'Fit audit')
        models += models_here
        if h=='-':
            null += n
        else:
            inj += n
    require(not expected_audit,'Missing simulation groups')
    require((inj,null,models)==(doc['injections'],doc['nulls'],doc['profiles']),'Totals')
    require((inj,null,models)==(2184000,246000,48570000),'Study size')
    summary = {}
    for r in read(folder,'sampling'):
        v,l,name = r['variant'],r['law'],r['parameter']
        require(int(r['n'])==doc['configs'][v]['counts']['null'],'Sampling count')
        q = [float(r[k]) for k in ('p025','p16','p50','p84','p975')]
        require(q==sorted(q),'Sampling quantiles')
        summary[v,l,name] = r['estimate']
    for v in MODELS:
        fit = doc['fits'][v]['null']
        p = fit['parameters']
        for l in LAWS:
            for name,x in p.items():
                close(summary[v,l,'binary_'+name],x)
            for name,x in fit['noise_mas'].items():
                close(summary[v,l,'sigma_'+name],x)
            for axis in 'en':
                close(summary[v,l,'offset_diff_'+axis.upper()],p['F606W_'+axis]-p['F814W_'+axis])
    changes = read(folder,'nuisance')
    require(len(changes)==18*2*2*2*8,'Nuisance table')
    for r in changes:
        require(int(r['n'])==doc['configs'][r['variant']]['counts']['benchmark'],
                'Nuisance draw count')
        require(float(r['p16'])<=float(r['p50'])<=float(r['p84']),'Nuisance quantiles')


def check_calibration(folder,doc):
    cal = {}
    for r in read(folder,'calibration'):
        v,law,t = r['variant'],r['law'],r['test']
        require((v,law,t) not in cal,'Repeated calibration')
        counts = doc['configs'][v]['counts']
        n,m = int(r['n']),int(r['holdout'])
        require(n==counts['null'] and m==counts['holdout'],'Calibration draw counts')
        o = doc['fits'][v]
        val = dict(A=o['fixed'][0],B=o['fixed'][1],target=max(o['fixed']),blind=o['peak_gain'])[t]
        close(r['observed'],val)
        close(r['reference'],max(val,float(r['floor'])))
        close(r['null_tail'],(int(r['above'])+1)/(n+1))
        close(r['false_rate'],int(r['alarms'])/m)
        require(float(r['cut99'])>val,'Detection review required')
        cal[v,law,t] = r
    require(len(cal)==len(doc['configs'])*8,'Calibration table size')
    expected = {(v,law,h,e,t) for v,cfg in doc['configs'].items() for law in LAWS
                for h in 'AB' for e in ([0.,.5] if 'eccentric' in cfg['counts'] else [0.])
                for t in ('target','blind',h)}
    bench = {}
    for r in read(folder,'benchmark'):
        v,law,h = key(r)
        e,t = float(r['ecc']),r['test']
        expected.remove((v,law,h,e,t))
        check_p(r)
        detections(r)
        close(r['mass_mj'],MASS)
        close(r['reference'],cal[v,law,t]['reference'])
        n = doc['configs'][v]['counts']['eccentric' if e else 'benchmark']
        require(int(r['n'])==n and int(r['weak'])>=int(r['raw_weak']),'Benchmark trials')
        close(r['weak_rate'],int(r['weak'])/n)
        require(float(r['upper95_high_floor'])>=float(r['upper95']),'Floor sensitivity')
        bench[v,law,h,e,t] = r
    require(not expected,'Missing benchmark rows')
    bins = defaultdict(lambda:[0,0,0,0])
    for r in read(folder,'orientation'):
        k = (*key(r),float(r['ecc']),r['parameter'])
        for i,field in enumerate(['n','target_weak','blind_weak','recovered']):
            bins[k][i] += int(r[field])
    for (v,law,h,e,t),r in bench.items():
        if v not in MODELS or t!='target':
            continue
        for field in ('abs_cosi','phase_deg','node_deg'):
            require(bins[v,law,h,e,field]==[int(r['n']),int(r['weak']),
                    int(bench[v,law,h,e,'blind']['weak']),int(r['recovered'])],'Geometry counts')
    return cal,bench


def check_curves(folder,doc,cal,bench):
    tables = defaultdict(list)
    for r in read(folder,'recovery'):
        detections(r)
        v,law,h = key(r)
        n = int(r['n'])
        require(n==doc['configs'][v]['counts']['grid'],'Trial count')
        for col in ('target_over','blind_over','host_over'):
            require(0<=int(r[col])<=n,'Exclusion count')
        tables[v,law,h].append(r)
    for (v,law,h),rows in tables.items():
        require([float(r['mass_mj']) for r in rows]==doc['configs'][v]['masses'],'Mass order')
    require(len(tables)==24,'Mass grids')
    expected = {(*k,test) for k in tables for test in ('target','blind',k[-1],'target_detect','recovered')}
    validation = {(*k,test) for k in tables for test in ('target','blind',k[-1])}
    for r in read(folder,'limits'):
        v,law,h = key(r)
        t = r['test']
        expected.remove((v,law,h,t))
        col = dict(target='target_over',blind='blind_over',target_detect='target_detect',
                   recovered='recovered').get(t,'host_over')
        value = recompute(tables[v,law,h],col)
        require(value is not None,'Unbracketed limit')
        close(r['limit_mj'],value)
        require(float(r['low_mj'])<=value<=float(r['high_mj']),'Monte Carlo interval')
        require(int(r['reps'])==doc['bootstrap'],'Bootstrap count')
        ref = {'target_detect':'target','recovered':'blind'}.get(t,t)
        close(r['reference'],cal[v,law,ref]['reference' if ref==t else 'cut99'])
    for r in read(folder,'coverage'):
        v,law,h = key(r)
        t = r['test']
        validation.remove((v,law,h,t))
        require(int(r['n'])==int(bench[v,law,h,0.,t]['n']),'Coverage size')
        require(int(r['n_null'])==int(cal[v,law,t]['holdout']),'Expected limit count')
        close(r['coverage'],1-int(r['false_exclusions'])/int(r['n']))
        require(float(r['coverage_lo'])<=float(r['coverage'])<=float(r['coverage_hi']),'Coverage interval')
    require(not expected and not validation,'Missing limits or validation')


def check_supplement(folder,doc,cal):
    reference = read(folder,'reference')
    require(len(reference)==60,'Independent fits')
    require(max(abs(float(r['delta_2loglike'])) for r in reference)<1.e-4,'Independent likelihood')
    checks = read(folder,'search')
    require(len(checks)==42,'Candidate search checks')
    for r in checks:
        require(int(r['n_all'])>16,'Expanded peak list')
        close(r['full_gain'],r['short_gain'])
        if r['law']=='observed':
            close(r['full_gain'],doc['fits'][r['variant']]['peak_gain'])
    scan = read(folder,'scan')
    require(len(scan)==960,'Frequency grid')
    close(scan[0]['period_d'],400.)
    close(scan[-1]['period_d'],10.)
    require(len(read(folder,'correlation'))==40,'HST correlation grid')
    forced = {}
    for r in read(folder,'physical'):
        forced[r['variant'],r['host']] = float(r['loss_vs_free'])
        o = doc['fits'][r['variant']]
        h = 'AB'.index(r['host'])
        close(float(r['loss_vs_free'])+float(r['delta_2ll_vs_null']),o['fixed'][h])
        close(r['forced_mj'],MASS)
        require(int(r['matching'])>=2 and abs(float(r['cosi']))<=1.,'Orientation fit')
    prof = read(folder,'profile')
    require(len(prof)==276,'Mass profile rows')
    curves = defaultdict(set)
    for r in prof:
        v,h,m = r['variant'],r['host'],float(r['mass_mj'])
        curves[v,h].add(m)
        close(float(r['loss_vs_free'])+float(r['delta_2ll_vs_null']),
              doc['fits'][v]['fixed']['AB'.index(h)])
        require(float(r['loss_vs_free'])>=-1.e-4 and int(r['matching'])>=2,
                'Physical profile consistency')
        if m==MASS:
            close(r['loss_vs_free'],forced[v,h],atol=1.e-5)
    require(len(curves)==12 and all(len(vals)==23 for vals in curves.values()),'Mass profile grid')
    stress = read(folder,'stress')
    keys = {(v,l,h,c) for v in MODELS for l in LAWS for h in 'AB'
            for c in ('weak_axis','profile_axis','profile_random')}
    direct_keys = keys.copy()
    for r in stress:
        v,l,h = key(r)
        keys.remove((v,l,h,r['case']))
        require(int(r['n'])==5000,'Stress count')
        close(r['reference'],cal[v,l,'target']['reference'])
        check_p(r)
    require(not keys,'Stress tests')
    direct = read(folder,'direct')
    for r in direct:
        v,l,h = key(r)
        direct_keys.remove((v,l,h,r['case']))
        close(r['observed_loss'],forced[v,h])
        require(int(r['n'])==3000 and 0<=int(r['optimizer_flags'])<=int(r['n']),
                'Direct test count')
        check_p(dict(r,weak=r['as_large'],p_weak=r['p_tail'],
                     passes=int(float(r['upper95'])<.05)))
    require(not direct_keys,'Likelihood ratio checks')
    ties = {(t,l) for t in ('offsets','jitter','both') for l in LAWS}
    for r in read(folder,'filter_tests'):
        ties.remove((r['tied'],r['law']))
        require(int(r['n'])==5000,'Frame test count')
        if r['tied'] in ('offsets','both'):
            for suffix in ('e','n'):
                close(r['F814W_'+suffix],r['F606W_'+suffix])
        if r['tied'] in ('jitter','both'):
            close(r['F814W_jitter'],r['F606W_jitter'])
        check_p(dict(r,weak=r['as_large'],p_weak=r['p_tail'],
                     passes=int(float(r['upper95'])<.05)))
    require(not ties,'Filter comparison tests')
    from robustness import groups
    stored = read(folder,'robustness')
    recalculated = list(groups(folder))
    require(len(stored)==len(recalculated)==16,'Familywise table size')
    for a,b in zip(stored,recalculated):
        for field in b:
            if isinstance(b[field],float):
                close(a[field],b[field])
            else:
                require(a[field]==str(b[field]),'Comparison family changed')
    return sum(int(r['n']) for r in stress+direct)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=DIR/'results')
    parser.add_argument('--checksums',action='store_true',help='Check exact published file digests')
    args = parser.parse_args()
    folder = args.results
    if args.checksums:
        records = read(folder,'checksums')
        files = {p.name for p in folder.iterdir() if p.is_file() and p.name!='checksums.tsv'
                 and p.suffix in ('.tsv','.png','.json')}
        require({r['file'] for r in records}==files,'Unexpected or missing published result')
        for r in records:
            require(checksum(folder/r['file'])==r['sha256'],'Digest mismatch: '+r['file'])
    doc = json.loads((folder/'summary.json').read_text())
    check_main(folder,doc)
    cal,bench = check_calibration(folder,doc)
    check_curves(folder,doc,cal,bench)
    stress = check_supplement(folder,doc,cal)
    print('Verified',doc['nulls'],'null simulations,',doc['injections'],'injections,',
          stress,'additional orientation and fixed-mass trials and 30000 filter tests')
    for host in 'AB':
        for t in ('target','blind'):
            limits = [float(r['limit_mj']) for r in read(folder,'limits')
                      if r['host']==host and r['test']==t]
            upper = max(float(r['upper95']) for (v,l,h,e,test),r in bench.items()
                        if e==0 and h==host and t==test)
            print(host,t,'range across six models',round(min(limits),5),round(max(limits),5),
                  'largest weak-signal upper bound including omissions',round(upper,6))


if __name__=='__main__':
    main()
