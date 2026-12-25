"""Age-specific, paired outcomes from the HAT-P-7 direct integrations.

A branch that physically ends has a known failure for all subsequent survival
endpoints. A stopped integration or an encounter outside the model has an
unknown outcome thereafter. First attainment and occupancy are distinct.
"""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'
AGES = (100_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000)
LOSS = {'disruption_A', 'disruption_B', 'disruption_c', 'impact_A', 'escape'}
STOPS = LOSS | {'stellar_encounter', 'failed'}
SETTINGS = {'main': (1e-8, 10000, 0), 'tight': (1e-10, 10000, 0),
            'weak': (1e-8, 1000000, 0), 'rep': (1e-8, 10000, 0),
            'full': (1e-8, 10000, 1)}
TIMES = ('c10', 'e40', 'e80', 'e90', 'e95', 'e99', 'q06', 'q03', 'flip',
         'compact', 'HJ', 'wide100', 'lost100')
FLAGS = (*TIMES, 'retro_first', 'HJ_at', 'retro_at', 'resident_1k', 'loss',
         'disrupted', 'escaped', 'c_before_e40', 'e40_before_c', 'same_step',
         'c_before_e90', 'e90_before_c', 'c_before_q03', 'q03_before_c')
BOOT_SEED = 57129
NBOOT = 50_000


def read_table(path):
    return pd.read_csv(path, sep='\t', float_precision='round_trip')


@lru_cache(None)
def initial(rep=False):
    prefix='rep_' if rep else ''
    raw = (HERE / 'inputs' / (prefix+'states.txt')).read_bytes()
    info = json.loads((HERE / 'inputs' / (prefix+'initial.json')).read_text())
    assert sha256(raw).hexdigest() == info['states_sha256']
    values = [row.split()[:6] for row in raw.decode().splitlines()]
    x = pd.DataFrame(values, columns=['j','id','phase','B','source','qc0'])
    x = x.astype({k: (float if k == 'qc0' else int) for k in x})
    assert len(x) == 192 and x.id.nunique() == (96 if rep else 24)
    assert np.array_equal(x.j, np.arange(192))
    if rep:
        assert (x.id == 1000+x.j//2).all() and (x.phase==0).all()
    else:
        assert x.source.nunique()==24 and (x.j == (x.id-50)*8 + x.phase*2+x.B).all()
        assert np.array_equal(x.phase, x.j//2%4)
    assert np.array_equal(x.B, x.j%2)
    assert (x.groupby('id')[['qc0','source']].nunique() == 1).all().all()
    return x


def load(group, folder=RESULTS):
    records = read_table(folder/f'{group}_snapshots.tsv.gz')
    assert set(records.group) == {group}
    assert not records.duplicated(['j','snapshot']).any()
    assert set(records.state) <= STOPS | {'active'}
    assert records.snapshot.str.fullmatch(r'latest|first|terminal|age[0-9]+').all()
    assert set(records.j).issubset(set(range(192)))
    fixed = initial(group=='rep').iloc[records.j].reset_index(drop=True)
    for k in ('id','phase','B','source'):
        assert np.array_equal(records[k], fixed[k]), k
    assert np.allclose(records.qc0, fixed.qc0, rtol=1e-13, atol=0)
    for field, value in zip(('eps','Qp','gr'), SETTINGS[group]):
        assert (records[field]==value).all(), field
    # Match and audit saved time series, retaining the last measured state.
    assert set(records.loc[records.snapshot=='latest','j']) == set(range(192))
    assert (records.yr >= 0).all()
    assert (records.loc[records.snapshot=='terminal','state'] != 'active').all()
    age = records.snapshot.str.startswith('age')
    assert (records.loc[age,'state'] == 'active').all()
    assert np.all(records.loc[age,'snapshot'].str[3:].astype(int) == records.loc[age,'yr'])
    ok = records.state!='failed'
    assert np.isfinite(records.loc[ok].select_dtypes('number').to_numpy()).all()
    inside = ((records.state=='active') & (records.a > 0) & (records.a < .1) & (records.e < .1))
    assert (records.loc[ok,'in_HJ'] == inside[ok]).all()
    assert (records.yr[ok] >= records.longest_HJ_yr[ok] - 1e-6).all()
    assert (records.longest_HJ_yr[ok] >= records.current_HJ_yr[ok] - 1e-6).all()
    assert (records.total_HJ_yr[ok] >= records.longest_HJ_yr[ok] - 1e-6).all()
    assert (records.loc[records.qc0<=10,'t_c10'] == -1).all()
    for j, data in records.groupby('j'):
        last = data.loc[data.snapshot=='latest'].iloc[0]
        assert data.yr.max()==last.yr
        assert (data.snapshot=='first').sum()==int(last.t_HJ >= 0)
        assert (data.snapshot=='terminal').sum()==int(last.state in STOPS)
        if last.state in STOPS:
            term = data.loc[data.snapshot=='terminal'].iloc[0]
            assert term.yr==last.yr and term.state==last.state
        if last.t_HJ >= 0:
            first = data.loc[data.snapshot=='first'].iloc[0]
            assert first.yr==last.t_HJ and first.in_HJ==1
            assert (last.psi_first > 90)==bool(last.retro_first)
            assert 0 <= last.t_compact <= last.t_HJ
        for age_yr in AGES:
            if last.yr>age_yr or (last.yr==age_yr and last.state=='active'):
                assert f'age{age_yr}' in set(data.snapshot), (j, age_yr)
        vals = data[['t_'+e for e in TIMES]].to_numpy()
        expected = last[['t_'+e for e in TIMES]].to_numpy(dtype=float)
        assert np.array_equal(vals, np.where(expected[None,:] <= data.yr.to_numpy()[:,None],
                                             expected[None,:], -1)), (group,j)
        for a,b in [('e40','e80'),('e80','e90'),('e90','e95'),('e95','e99'),
                    ('q06','q03'),('wide100','lost100')]:
            if last['t_'+b]>=0:
                assert 0 <= last['t_'+a] <= last['t_'+b]
    return records


def branch(last, snap, T):
    """For first events count physical competition. Never backfill from later ages."""
    t = last.yr
    absorbed = last.state in LOSS and t<=T
    measured = snap is not None and snap.state=='active' and snap.yr==T
    if t>T and not measured:
        raise ValueError(f'Missing checkpoint for branch {last.j} at {T}')
    assert not (absorbed and measured)
    observed = measured or absorbed
    observed_to = min(T, t)
    result = dict(group=last.group, age=T, j=last.j, id=last.id, phase=last.phase, B=last.B,
                  source=last.source, qc0=last.qc0, observed_yr=observed_to,
                  status='active' if measured else last.state if last.state!='active' else 'censored')
    no = 0 if observed else np.nan
    for kind in TIMES:
        crossing = getattr(last, 't_'+kind)
        result[kind] = 1 if 0 <= crossing <= observed_to else no
        result['t_'+kind] = crossing if result[kind]==1 else np.nan
    if last.qc0<=10:
        result['c10'] = np.nan  # ineligible
    for b in ['e40','e90','q03']:
        ckey, bkey = 'c_before_'+b, b+'_before_c'
        tc, tb = result['t_c10'], result['t_'+b]
        if last.qc0<=10:
            ahead = behind = tie = np.nan
        elif np.isfinite(tc) and np.isfinite(tb):
            ahead, behind, tie = int(tc<tb), int(tb<tc), int(tc==tb)
        else:
            ahead = 0 if np.isfinite(tb) else no
            behind = 0 if np.isfinite(tc) else no
            tie = 0 if np.isfinite(tb) or np.isfinite(tc) else no
        result[ckey], result[bkey] = ahead, behind
        if b=='e40':
            result['same_step'] = tie
    attained = result['HJ']==1
    result.update(
        retro_first=int(last.psi_first>90) if attained else no,
        psi_first=last.psi_first if attained else np.nan,
        HJ_at=int(snap.in_HJ) if measured else no,
        retro_at=int(snap.in_HJ and snap.psi>90) if measured else no,
        resident_1k=int(snap.in_HJ and snap.current_HJ_yr>=1000) if measured else no,
        loss=int(absorbed) if observed else np.nan,
        disrupted=int(absorbed and last.state!='escape') if observed else np.nan,
        escaped=int(absorbed and last.state=='escape') if observed else np.nan)
    for k in ('a','e','q','qc','psi','current_HJ_yr'):
        result[k+'_at'] = getattr(snap,k) if measured else np.nan
    for k in ('dmin','min_d_over_dis','qmin','emax','qcmin','longest_HJ_yr','max_dL_Lb'):
        result[k+'_to_obs'] = getattr(snap if measured else last,k)
    return result


def age_table(records, ages=AGES):
    latest = records.loc[records.snapshot=='latest'].sort_values('j')
    rows = []
    for age in ages:
        states = {r.j:r for r in records[records.snapshot==f'age{age}'].itertuples()}
        for r in latest.itertuples():
            rows.append(branch(r,states.get(r.j),age))
    return pd.DataFrame(rows)


def sign_flip(diffs):
    """Exact two-sided distribution under exchangeable signs of whole draw effects."""
    return _sign_flip(tuple(sorted(abs(x) for x in diffs if x)),abs(sum(diffs)))


@lru_cache(None)
def _sign_flip(diffs,total):
    distribution = Counter({0:1})
    for x in diffs:
        updated = Counter()
        for k, count in distribution.items():
            updated[k+x] += count
            updated[k-x] += count
        distribution = updated
    return sum(c for k,c in distribution.items() if abs(k)>=total) / 2**len(diffs)


@lru_cache(None)
def resamples(n):
    return np.random.default_rng(BOOT_SEED).integers(n, size=(NBOOT,n))


@lru_cache(None)
def drawing_tests(diffs,phases=4):
    u = np.array(diffs, dtype=float)
    scale=100./phases
    loo = (u.sum()-u)*scale/(len(u)-1)
    if np.ptp(u)>0:
        lo, hi = np.percentile(u[resamples(len(u))].mean(axis=1)*scale, [2.5,97.5])
    else:
        lo, hi = np.nan, np.nan
    return dict(delta_pp=float(u.mean()*scale), lo95_pp=lo, hi95_pp=hi,
                p_flip=sign_flip(diffs), positive_draws=int((u>0).sum()),
                negative_draws=int((u<0).sum()), loo_min_pp=loo.min(), loo_max_pp=loo.max())


@lru_cache(None)
def incomplete_tests(lower,upper,phases):
    # For any bootstrap resample each draw has nonnegative multiplicity, so the
    # lower/upper imputations bound every bootstrap quantile. This is a sensitivity
    # envelope under the design, not a model for the missing trajectories.
    low=drawing_tests(lower,phases)
    high=drawing_tests(upper,phases)
    choices=[range(a,b+1) for a,b in zip(lower,upper)]
    result=dict(envelope_lo_pp=low['lo95_pp'] if len(set(lower))>1 else low['delta_pp'],
                envelope_hi_pp=high['hi95_pp'] if len(set(upper))>1 else high['delta_pp'])
    if prod(len(r) for r in choices)<=4096:
        values=[sign_flip(u) for u in product(*choices)]
        result.update(min_p_possible=min(values),max_p_possible=max(values))
    return result


def paired(x, name):
    """Calculate bounds across all assignments of censored branch outcomes."""
    assert np.all((x.B.to_numpy()==np.arange(len(x))%2))
    blocks=x.groupby('id').size()
    assert blocks.nunique()==1 and x.id.is_monotonic_increasing
    phases=int(blocks.iloc[0]//2)
    assert phases in (1,4)
    v = x[name].to_numpy(dtype=float).reshape(-1,2)
    assert set(v[np.isfinite(v)]) <= {0.,1.}
    n = len(v)
    u0, u1 = np.isnan(v).sum(axis=0)
    a, b = np.nansum(v,axis=0).astype(int)
    data = dict(endpoint=name, pairs=n, draws=n//phases, without=a, with_B=b, unknown0=u0, unknown1=u1,
                min_delta_pp=100*(b-a-u0)/n, max_delta_pp=100*(b+u1-a)/n,
                neither=((v==0).all(axis=1)).sum(), both=((v==1).all(axis=1)).sum(),
                only0=((v[:,0]==1)&(v[:,1]==0)).sum(), only1=((v[:,0]==0)&(v[:,1]==1)).sum())
    if not (u0 or u1):
        counts = (v[:,1]-v[:,0]).reshape(-1,phases).sum(axis=1).astype(int)
        data.update(drawing_tests(tuple(counts.tolist()),phases))
    else:
        def bounds(k):
            d=np.nan_to_num(v[:,1],nan=k)-np.nan_to_num(v[:,0],nan=1-k)
            return tuple(d.reshape(-1,phases).sum(axis=1).astype(int).tolist())
        data.update(incomplete_tests(bounds(0),bounds(1),phases))
    return data


def contrasts(table):
    rows = []
    for (group,t), data in table.groupby(['group','age'], sort=False):
        data = data.sort_values('j')
        for subset, mask, names in [
            ('all',data.qc0>0, [k for k in FLAGS if k!='c10' and 'before' not in k and k!='same_step']),
            ('qc0_gt10',data.qc0>10,FLAGS),
            ('qc0_le10',data.qc0<=10,('HJ_at','HJ','loss','e40','e90','q03')),
            ('qc0_ge8',data.qc0>=8,('e40','e90','q03','loss','HJ_at','HJ'))]:
            eligible = data.loc[mask]
            for k in names:
                rows.append(dict(group=group,age=t,subset=subset,**paired(eligible,k)))
    return pd.DataFrame(rows)


def changes(table):
    """Matched classifications across settings. Each change counts one branch."""
    rows = []
    for (T,B), x in table.groupby(['age','B']):
        a = x[x.group=='main'].set_index('j')
        if a.empty: continue
        for group, other in x[x.group.isin(['tight','weak','full'])].groupby('group'):
            b = other.set_index('j').loc[a.index]
            for k in FLAGS:
                keep = (a.qc0>10) if k=='c10' or 'before' in k or k=='same_step' else (a.qc0>0)
                av,bv = a.loc[keep,k], b.loc[keep,k]
                valid = av.notna() & bv.notna()
                rows.append(dict(other=group,age=T,B=B,endpoint=k,eligible=len(av),
                                 compared=valid.sum(),main_only=((av==1)&(bv==0)).sum(),
                                 other_only=((av==0)&(bv==1)).sum(),
                                 both_yes=((av==1)&(bv==1)).sum(),both_no=((av==0)&(bv==0)).sum(),
                                 unknown=(~valid).sum()))
    return pd.DataFrame(rows)


def save(df,path):
    df.to_csv(path, sep='\t', index=False, float_format='%.15g', na_rep='')


def analyse(groups,ages,folder=RESULTS,out=RESULTS):
    tables, raw = [], []
    for group in groups:
        records = load(group,folder)
        latest = records.loc[records.snapshot=='latest'].sort_values('j')
        raw.append(latest)
        tables.append(age_table(records,ages[group]))
    outcomes = pd.concat(tables,ignore_index=True)
    tests = contrasts(outcomes)
    out.mkdir(exist_ok=True,parents=True)
    save(outcomes,out/'outcomes.tsv')
    save(pd.concat(raw,ignore_index=True),out/'latest.tsv')
    save(tests,out/'contrasts.tsv')
    save(changes(outcomes),out/'agreement.tsv')
    info = tests[(tests.subset=='all') & tests.endpoint.isin(['HJ_at','HJ','loss'])]
    print(info[['group','age','endpoint','without','with_B','unknown0','unknown1',
                'min_delta_pp','max_delta_pp','p_flip']].to_string(index=False))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('groups',nargs='*',default=list(SETTINGS))
    p.add_argument('--max-age',type=int,default=2_000_000)
    for g in SETTINGS:
        p.add_argument('--'+g+'-age',type=int)
    p.add_argument('--input',type=Path,default=RESULTS)
    p.add_argument('--out',type=Path,default=RESULTS)
    a = p.parse_args()
    ages = {g:[t for t in AGES if t<=(getattr(a,g+'_age') or a.max_age)]
            for g in a.groups}
    analyse(a.groups,ages,a.input,a.out)
