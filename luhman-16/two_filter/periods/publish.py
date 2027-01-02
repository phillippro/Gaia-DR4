"""Build aggregate tables from verified complete compute-node checkpoints. No raw astrometry."""
import argparse
from collections import defaultdict
import csv
import gzip
import io
import json
from pathlib import Path
import platform
import numpy as np
import scipy

from foundation import (ARCHIVE, BENCH, GRID, KEEP, LAWS, MIN_POWER, MODELS, PARENT,
                        PERIODS, PUB, SEARCH_GRID, SEED, SPARSE, TARGET, encode,
                        fingerprints, sample, tsv)
import assess
import calibrate
import challenge as ch
import collect_range as estimates
import curves
import inject_range as sim
import references as ref


def text_rows(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def ordered(name,rows):
    # JSON checkpoints sort fields by name. Restore the physical identifiers first.
    head = ['variant','ecc','id','period_d','host','law']
    fields = {
        'limits':['n','per_mj_mas','axis_au','target95','target95_lo','target95_hi',
                  'blind95','blind95_lo','blind95_hi','recovery95','recovery95_lo',
                  'recovery95_hi','target_guard','blind_guard','guard_k'],
        'curves':['mass_mj','n','target_over','blind_over','target_guard_weak',
                  'blind_guard_weak','target_detect','blind_detect','wrong_host','alias','recovered'],
        'validation':['n','target95','target_pass','blind95','blind_pass','recovery95',
                      'recovery_pass','guard','target_guard_weak','blind_guard_weak'],
        'benchmark':['mass_mj','n','target_weak','target_upper','blind_weak','blind_upper',
                     'recovered','target_coverage','blind_coverage'],
        'midpoints':['right_d','mid_d','n','blind95','blind_pass','recovery95',
                     'recovery_pass','guard','blind_guard_weak'],
        'orientation':['test','mass_mj','abs_cosi_min','n'],
        'audit':['n','hypotheses','P_changed','parallax_changed','frame_changed','noise_changed'],
    }
    keys = head+fields.get(name,[])
    keys += [k for k in rows[0] if k not in keys]
    return [{k:x[k] for k in keys} for x in rows]


def packed(path,rows):
    # mtime and embedded filename are fixed to make regeneration deterministic.
    with path.open('wb') as raw, gzip.GzipFile(fileobj=raw,filename='',mode='wb',mtime=0) as f:
        with io.TextIOWrapper(f,encoding='utf-8',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
            writer.writeheader()
            for row in rows:
                writer.writerow({k:format(v,'.12g') if isinstance(v,float) else v
                                 for k,v in row.items()})


def get_checks(v,layer,idx,mid):
    rows = json.loads(assess.file(v,layer,mid,idx).read_text())
    name = 'midpoints' if mid else 'validation'
    if len(rows)!=4:
        raise ValueError('Missing challenge set')
    for i,r in enumerate(rows):
        k = curves.cell(v,layer,idx,LAWS[i//2],i%2)
        if any(r[name][field]!=x for field,x in k.items()):
            raise ValueError('Mismatched challenge record')
    return rows


def check_inputs(d,v,layer,mid):
    cfg = ch.setup(v,layer,mid,d)
    stored = json.loads((assess.folder(v,layer,mid)/'manifest.json').read_text())
    if stored!=dict(challenge=cfg,source=fingerprints(['assess.py'])):
        raise ValueError(f'Unverified assessment for {v}/{layer}')


def extend(data,rows):
    for row in rows:
        for name,z in row.items():
            if isinstance(z,list):
                data[name].extend(z)
            else:
                data[name].append(z)


def reduction(pilot=False,ids=None):
    data = defaultdict(list)
    sources = {}
    measured = {}
    for layer,v in estimates.STUDIES:
        if pilot and (v!='joint' or layer!='circular'):
            continue
        d = sample(v)
        check_inputs(d,v,layer,False)
        core = v=='joint' and layer=='circular'
        if core and not pilot:
            check_inputs(d,v,layer,True)
        if layer=='circular':
            names = calibrate.DIRECTORY/v
            measured[v] = json.loads((names/'measured.json').read_text())
            sources[v] = json.loads((names/'manifest.json').read_text())['parent']
        for idx in (ids if pilot else estimates.indices(v,layer)):
            rows = estimates.read(v,layer,idx)
            values = get_checks(v,layer,idx,False)
            extend(data,rows)
            extend(data,values)
            if core and not pilot and idx<len(PERIODS)-1:
                extend(data,get_checks(v,layer,idx,True))
    # Nuisance and inclination summaries are reported for the landmarks only.
    data['nuisance'] = [row for row in data['nuisance'] if row['period_d'] in SPARSE]
    return data,sources,measured


def summary(data,sources,measured,out):
    n = len(data['limits'])
    if (n!=4*(len(PERIODS)+7*len(SPARSE))
            or len(data['midpoints'])!=4*(len(PERIODS)-1)
            or len(data['validation'])!=n or len(data['benchmark'])!=n):
        raise ValueError('Incomplete campaign')
    for name in ('calibration','null_fits','depth','matrix','stationary','restart','restart_calibration'):
        if not (out/(name+'.tsv')).exists():
            raise FileNotFoundError(name)
    count = {}
    for layer,v in estimates.STUDIES:
        tag = v+'_'+layer
        def include(r):
            return r['variant']==v and r['ecc']==(.5 if layer=='eccentric' else 0.)
        count[tag] = dict(training=sum(r['n'] for r in data['audit'] if include(r)),
                          validation=sum(r['total'] for r in data['validation'] if include(r)),
                          periods=len(estimates.indices(v,layer)))
    main = sum(row['training'] for row in count.values())
    validation = sum(row['validation'] for row in count.values())
    mid = sum(r['total'] for r in data['midpoints'])
    total = main+validation+mid
    null_profiles = sum(int(r['alternatives']) for r in text_rows(out/'null_fits.tsv'))
    if len(text_rows(out/'calibration.tsv'))!=ref.N_FLOORS:
        raise ValueError('Missing calibration rows')
    old = sum(z['counts'][st]*len(LAWS) for z in sources.values() for st in ('null','holdout'))
    code = set(sim.SOURCES+estimates.SOURCES+ch.SOURCES+calibrate.SOURCES)
    code.update(['assess.py','crosscheck.py','stationary.py','restart.py','publish.py'])
    return dict(period_count=len(PERIODS),blind_frequencies=len(SEARCH_GRID),
                landmarks_d=SPARSE.tolist(),target_d=TARGET,benchmark_mj=BENCH,
                angles_mas=sim.ANGLES.tolist(),mass_prune_tolerance_mas=.006,
                preselection_per_host=KEEP,seed=SEED,training_stage=sim.STAGES,
                challenge_stage=ch.STAGE,challenge_counts=ch.COUNTS,
                training_counts=sim.COUNTS,trial_block=sim.BLOCK,
                calibration_per_law=calibrate.DENSE_N,
                min_power=MIN_POWER,floor_tests=ref.N_FLOORS,mass_test_bound=ref.N_MASS,
                floor_alpha=ref.FLOOR_ALPHA,mass_alpha=ref.MASS_ALPHA,
                bootstrap_seed=curves.BOOT_SEED,bootstrap_landmarks=ref.REPS,
                bootstrap_dense=ref.REPS//2,by_model=count,reused_nulls_including_holdout=old,
                recalibrated_wave_fits=null_profiles,training=main,validation=validation,
                midpoints=mid,injections=total,profiles_per_injection=3+2*KEEP,
                new_simulation_profiles=null_profiles+total*(3+2*KEEP),
                supplemental=dict(restart_planets=sum(int(r['n']) for r in text_rows(out/'restart.tsv')),
                                  restart_nulls=12000,depth_examples=len(text_rows(out/'depth.tsv')),
                                  independent_fits=len(text_rows(out/'matrix.tsv'))),
                starts_per_fit=2,source_sha256=fingerprints(sorted(code)),
                parent_sha256=sources['joint']['source'],fit={v:{
                    'span_days':x['span_days'],'peak_gain':x['peak_gain'],'peak_days':x['peak_days'],
                    'peak_host':x['peak_host'],'scores_at_214':x['fixed'],
                    'mass_mj':x['null']['mass_mj'],'parallax_mas':x['null']['parameters']['plx'],
                    'n_gaia':x['n_gaia'],'n_visits':x['n_visits'],'input_sha':x['input_sha']}
                    for v,x in measured.items()},
                versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pilot',type=int,nargs='+',help='Check selected primary IDs independently')
    args = ap.parse_args()
    pilot = args.pilot is not None
    out = ARCHIVE/'pilot' if pilot else PUB
    out.mkdir(parents=True,exist_ok=True)
    data,sources,measured = reduction(pilot,args.pilot)
    if not pilot:
        doc = summary(data,sources,measured,out)
        path = out/'summary.json'
        path.write_text(encode(path,doc))
        print('Injection totals',doc['training'],doc['validation'],doc['midpoints'])
    for name,rows in data.items():
        rows = ordered(name,rows)
        if name=='curves':
            packed(out/'curves.tsv.gz',rows)
        else:
            tsv(out/(name+'.tsv'),rows)
        print(name,len(rows))
    for name in curves.MAIN:
        print(name,'unbracketed',sum(r[name]=='' for r in data['limits']))
    print('Aggregate tables complete')


if __name__=='__main__':
    main()
