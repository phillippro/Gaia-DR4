"""Offline independent recount of the public tables. Standard library only."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import math

HERE = Path(__file__).resolve().parent
TARGET = 214.48
STUDIES = ('primary', 'gaia')


def read(file):
    with file.open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b, tol=2.e-8):
    check(math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol), f'{a} != {b}')


def group_key(row):
    return row['variant'], row['law'], row['host'], float(row['period_d'])


def check_crossing(rows, result, metric, column, level):
    # Find the first mass above the last failure, in reverse order, using
    # integer success counts rather than the rounded recovery fractions.
    upper = None
    for row in reversed(rows):
        rate = int(row[column])/int(row['trials'])
        if rate < level:
            break
        upper = (float(row['mass_mj']), rate)
    else:
        check(result[metric+'_status']=='below' and not result[metric], 'Left censoring')
        return
    if upper is None:
        check(result[metric+'_status']=='above' and not result[metric], 'Right censoring')
        return
    x = float(row['mass_mj'])
    m = x+(upper[0]-x)*(level-rate)/(upper[1]-rate)
    check(result[metric+'_status']=='bracketed', 'Extrapolation')
    close(result[metric], m)
    if result[metric+'_lo'] and result[metric+'_hi']:
        check(0 < float(result[metric+'_lo']) <= float(result[metric+'_hi']), 'Interval order')


def verify_study(folder, study):
    doc = json.loads((folder/'summary.json').read_text())
    setups, verification = doc['setup'], doc['verification']
    obs = doc['observed'][study]
    check(obs['g_visits']==155 and obs['counts'][:2]==[80,75], 'Wrong Gaia sample')
    for v, model in doc['observed'].items():
        n = 1+math.ceil(setups[v]['config']['over']*model['span_days']*(.1-1/400))
        check(model['n_frequencies']==n, f'Grid inconsistent with span for {v}')
    check(obs['hst_visits']==(0 if study=='gaia' else 12), 'Wrong HST data')
    check(doc['replicates']>=1000, 'Insufficient bootstrap replicates')
    check(obs['peak_score']>max(obs['fixed_score']), 'Unexpected target statistic')
    rows, limits, calibration, diagnostics = [], [], [], []
    for prefix in (['', 'control_'] if study=='primary' else ['']):
        rows.extend(read(folder/(prefix+'recovery.tsv')))
        limits.extend(read(folder/(prefix+'limits.tsv')))
        calibration.extend(read(folder/(prefix+'calibration.tsv')))
        diagnostics.extend(read(folder/(prefix+'nuisance.tsv')))
    q = {(r['variant'],r['law']): r for r in calibration}
    check(len(q)==len(calibration), 'Duplicate calibration')
    actual_size = defaultdict(int)
    starts = defaultdict(int)
    for (name, law), r in q.items():
        cfg = setups[name]['config']
        n, test = int(r['nulls']), int(r['holdout'])
        check(n==cfg['null'] and test==cfg['holdout'], 'Wrong calibration size')
        close(r['global_tail'], (1+int(r['global_tail_hits']))/(1+n))
        close(r['false_fraction'], int(r['false_alarms'])/test)
        close(r['target_false_fraction'], int(r['target_false_alarms'])/test)
        close(r['observed'], doc['observed'][name]['peak_score'])
        close(r['power_constrained'], max(float(r['power_floor']),float(r['observed'])))
        check(float(r['threshold_lo'])<=float(r['threshold'])<=float(r['threshold_hi']),
              'Calibration limits')
        actual_size[name] += n+test
        starts[name] += (n+test)*2*(3+4*cfg['keep'])
    cells = defaultdict(list)
    benchmark = {}
    for r in rows:
        key = group_key(r)
        name, law, host, period = key
        check(host in ('A','B') and 10<=period<=400, 'Invalid injection')
        n, count = int(r['trials']), int(r['recovered'])
        cfg = setups[name]['config']
        check(n==(cfg['target'] if period==TARGET else cfg['regular']), 'Wrong cell size')
        for k in ('recovered','wrong_host','alias','detected','above_observed',
                  'above_constrained','above_fixed','above_known'):
            if k=='above_known' and period!=TARGET:
                check(not r[k], 'Known test supplied outside target')
                continue
            check(0<=int(r[k])<=n, f'Invalid count {k}')
        check(count+int(r['wrong_host'])+int(r['alias'])==int(r['detected']), 'Classification')
        check(int(r['above_constrained'])<=int(r['above_observed']), 'Power constraint')
        close(count/n, r['recovery'])
        check(float(r['low95'])-1e-10<=count/n<=float(r['high95'])+1e-10, 'Wilson interval')
        b = doc['observed'][name]
        m = b['mass_mj']['AB'.index(host)]
        alpha = b['binary'][8]*((period/365.25)**2*m/1047.35)**(1/3)*float(r['mass_mj'])/m
        close(alpha, r['alpha_mas'])
        if float(r['mass_mj'])==.179275:
            benchmark[key] = r
        # The observed-residual runs use two cuts on the same simulations.
        if name!='observed' or law=='cluster':
            actual_size[name] += n
            starts[name] += n*2*(2+2*cfg['keep'])
        cells[key].append(r)
    expected = {(v,law,host,p) for v,s in setups.items()
                for law in (['cluster','mixture'] if v=='observed' else s['config']['laws'])
                for host in 'AB' for p in s['config']['periods']}
    check(set(cells)==set(benchmark)==expected=={group_key(x) for x in limits}, 'Grid coverage')
    check(len(limits)==len(cells), 'Duplicate curve')
    for result in limits:
        key = group_key(result)
        sub = cells[key]
        masses = [float(r['mass_mj']) for r in sub]
        check(masses==sorted(set(masses)), 'Nonmonotone mass grid')
        ref = study if key[0] in ('observed','eccentric') else key[0]
        close(result['threshold'], q[ref,key[1]]['threshold'])
        for name, col, level in [('blind50','recovered',.5), ('blind90','recovered',.9),
                                 ('blind95','recovered',.95), ('any95','detected',.95),
                                 ('data95','above_observed',.95), ('pc95','above_constrained',.95),
                                 ('fixed95','above_fixed',.95), ('known95','above_known',.95)]:
            if key[-1]!=TARGET and name in ('fixed95','known95'):
                check(not result[name], 'Uncalibrated period')
            else:
                check_crossing(sub, result, name, col, level)
        if result['pc95'] and result['data95']:
            check(float(result['pc95'])>=float(result['data95'])-1.e-8, 'Reversed constraint')
    for name in setups:
        v = verification[name]
        check(v['raw_records_checked'], 'Missing full fit audit')
        check(v['data_sets']==actual_size[name], f'Count mismatch for {name}')
        check(v['optimiser_starts']==starts[name], f'Fit count mismatch for {name}')
    for r in diagnostics:
        for col in ('orbit_changed', 'noise_changed'):
            check(int(r[col]) > 0, f'No refit {r}')
    print(f"{study} verified {sum(actual_size.values()):,} data sets, {sum(starts.values()):,} "
          f"optimiser starts, {len(limits)} curves and {len(rows)} mass cells")
    return {group_key(r):r for r in limits}, benchmark


def checks(folder, limits, benchmark):
    totals = defaultdict(lambda: [0,0,0])
    for row in read(folder/'inclination.tsv'):
        k = ('primary',row['law'],row['host'],TARGET)
        for j, col in enumerate(('trials','recovered','above_constrained')):
            totals[k][j] += int(row[col])
    check(len(totals)==4, 'Incomplete orientation study')
    for k, values in totals.items():
        check(values==[int(benchmark[k][c]) for c in ('trials','recovered','above_constrained')],
              'Inclination subtotals')
    ref = read(folder/'reference.tsv')
    check(len(ref)==20 and max(abs(float(r['delta_2loglike'])) for r in ref)<1.e-5, 'SciPy check')
    scan = read(folder/'search_check.tsv')
    check(len(scan)==15, 'Search audit size')
    for row in scan:
        check(row['short_host']==row['all_host']==row['grid_host'], 'Winner changed host')
        close(row['short_gain'], row['all_gain'])
        close(row['short_period'], row['all_period'])
        check(abs(1/float(row['short_period'])-1/float(row['grid_period']))<.5/1965.52,
              'Winner changed frequency')
    check(len(read(folder/'observed_scan.tsv'))==960, 'Missing exhaustive grid')
    cross = read(folder/'crosscheck.tsv')
    check(len(cross)==65 and sum(r['sample'].startswith('omit_') for r in cross)==35,
          'Missing sample or year-omission check')
    primary = json.loads((folder/'summary.json').read_text())['observed']['primary']
    for row in cross:
        if row['sample']=='joint':
            close(row['peak_gain'], primary['peak_score'], 1e-6)
            if float(row['test_d'])==TARGET:
                close(row['gain'], primary['fixed_score']['AB'.index(row['host'])], 1e-6)
    restart = read(folder/'restart_check.tsv')
    check(sum(int(r['n']) for r in restart)==2100, 'Restart count')
    extra = read(folder/'confirmation.tsv')
    seen = set()
    for row in extra:
        k = ('primary',row['law'],row['host'],TARGET)
        kind = row['check']
        seen.add((k,kind))
        close(row['mass_mj'], .179275 if kind=='benchmark' else limits[k][kind])
        close(row['fraction'],int(row['hits'])/int(row['trials']))
        col = {'pc95':'above_constrained', 'blind95':'blind_hits','known95':'known_hits',
               'fixed95':'above_fixed', 'benchmark':'blind_hits'}[kind]
        check(row['hits']==row[col], 'Confirmation metric')
    check(len(seen)==len(extra)==20, 'Confirmation coverage')
    validate_coverage(folder, limits, extra)
    print(f"Verified {sum(int(r['trials']) for r in extra):,} independent injections and numerical checks")


def validate_coverage(folder, limits, extra):
    holdouts = {r['law']: int(r['holdout']) for r in read(folder/'calibration.tsv')}
    reference = {(r['law'],r['host'],r['check']):r for r in extra}
    expected = read(folder/'expected_limits.tsv')
    coverage = read(folder/'coverage.tsv')
    seen = set()
    for r in expected:
        key = ('primary',r['law'],r['host'],float(r['period_d']))
        seen.add(key)
        close(r['measured_pc95'], limits[key]['pc95'])
        n = int(r['null_trials'])
        check(n==holdouts[r['law']], 'Wrong hold-out count')
        check(0<=int(r['below_benchmark'])<=n, 'Invalid benchmark count')
        close(r['fraction_below_benchmark'],int(r['below_benchmark'])/n)
    check(len(seen)==len(expected) and seen=={k for k in limits if k[0]=='primary'},
          'Missing expected limits')
    seen = set()
    for r in coverage:
        key = r['law'],r['host'],r['check']
        seen.add(key)
        src = reference[key]
        close(r['true_mass_mj'], src['mass_mj'])
        close(r['period_d'], TARGET)
        n = int(r['trials'])
        check(n==int(src['trials']) and 0<=int(r['excluded'])<=n, 'Wrong coverage counts')
        close(r['coverage'],1-int(r['excluded'])/n)
        check(0 <= float(r['low95'])<=float(r['coverage'])<=float(r['high95'])<=1,
              'Coverage interval')
    check(len(seen)==len(coverage) and seen==set(reference), 'Missing coverage tests')
    for r in coverage+expected:
        check(int(r['below_grid'])==int(r['above_grid'])==0, 'Limit outside grid')
        q = [float(r['pc95_'+tag]) for tag in ('025','16','50','84','975')]
        check(q==sorted(q) and min(q)>0, 'Limit distribution')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=HERE/'results')
    args = parser.parse_args()
    x, bench = verify_study(args.results,'primary')
    verify_study(args.results/'gaia','gaia')
    checks(args.results, x, bench)
    manifest = args.results/'checksums.tsv'
    if manifest.exists():
        for row in read(manifest):
            path = args.results/row['file']
            check(row['sha256']==hashlib.sha256(path.read_bytes()).hexdigest(), f'Changed file {path}')
    print("PASS")


if __name__=='__main__':
    main()
