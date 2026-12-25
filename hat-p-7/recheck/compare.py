"""Audit the two WHFast runs. Never interpret a handover as a physical outcome."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
STEPS = ('main', 'half')
ENDPOINTS = ('cross10', 'excite40')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_ic(ic):
    require(len(ic) == 96 and np.array_equal(4*(ic.id-50)+ic.phase, np.arange(96))
            and ic.phase.isin(range(4)).all(), 'Expected 24 systems with four ordered phases each')
    require(ic.source.nunique() == 24, 'Overlapping source rows between systems')
    fixed = ['source','star','mass','sma','ecc','w','phi','nodeB','wB','IB','qc']
    require((ic.groupby('id')[fixed].nunique() == 1).all().all(), 'Orbit changes within system')
    require(np.isfinite(ic.to_numpy()).all() and np.allclose(ic.qc, ic.sma*(1-ic.ecc)),
            'Invalid elements or initial pericentre')


def read_screen(directory, ic):
    df = pd.read_csv(directory / 'screen.csv').sort_values('j').reset_index(drop=True)
    require(np.array_equal(df.j, np.arange(192)), 'Missing or duplicate branch')
    require(np.array_equal(df[['id','phase']], ic[['id','phase']].to_numpy().repeat(2, axis=0))
            and np.array_equal(df.B, df.j % 2), 'Incorrect phase or companion assignment')
    require(df.trigger.isin(['direct','end','switch','failed']).all(), 'Unknown screen status')
    df['q0'] = ic.qc.to_numpy().repeat(2)
    df['source'] = ic.source.to_numpy().repeat(2)
    valid = df.trigger != 'failed'
    require(((df.q0[valid] < 8) == df.trigger[valid].eq('direct')).all(), 'Incorrect direct routing')
    require((df.t0[valid].between(0, 1e6) & (df.t0[valid] % 100 == 0)).all()
            and ((df.t0[valid] == 1e6) == df.trigger[valid].eq('end')).all()
            and (df.loc[df.trigger.eq('direct'), 't0'] == 0).all(), 'Invalid screen duration')
    require(df.drift[valid].between(0, 1e-4).all(), 'Invalid accepted energy drift')
    return df.drop(columns=['sec'])


def history(directory, row):
    a = np.load(directory / f's{row.j}.npy', allow_pickle=False)
    require(a.shape == (int(row.t0/100), 7) and np.isfinite(a).all() and
            np.array_equal(a[:,0], np.arange(100, row.t0+1, 100)), f'Bad history for {row.j}')
    require((np.abs(a[:,1]-3) <= .8).all() and (a[:,2] <= .65).all()
            and (a[:,5] >= 6.5).all() and np.allclose(a[:,5], a[:,3]*(1-a[:,4]))
            and (a[:,6] <= 1e-4).all() and np.isclose(a[:,6].max(), row.drift, atol=1e-14),
            f'Unaccepted checkpoint for {row.j}')
    return a


def measure(a, duration, q0):
    # Zero exposure is missing, never a negative result.
    if duration <= 0 or not np.isfinite(duration):
        return dict(qmin=np.nan, emax=np.nan, cross10=np.nan, excite40=np.nan)
    v = a[:int(duration/100)]
    qmin, emax = v[:,5].min(), v[:,2].max()
    return dict(qmin=qmin, emax=emax, cross10=int(qmin < 10) if q0 > 10 else np.nan,
                excite40=int(emax > .4))


def collect(root, ic):
    df = pd.concat([read_screen(root / step, ic).assign(step=step) for step in STEPS],
                   ignore_index=True)
    df['available'] = df.t0.where(df.trigger != 'failed', 0)
    # The original window matches B=0 and B=1. The shared one also matches both time steps.
    for name, keys in [('paired',['step','id','phase']), ('shared',['id','phase'])]:
        df[name+'_yr'] = df.groupby(keys).available.transform('min')
    records = []
    for row in df.itertuples():
        data = history(root / row.step, row) if row.available > 0 else None
        record = {}
        for name, yr in [('paired',row.paired_yr), ('shared',row.shared_yr)]:
            record.update({name+'_'+key: val for key,val in measure(data, yr, row.q0).items()})
        records.append(record)
    return pd.concat([df.drop(columns='available'), pd.DataFrame(records)], axis=1)


def sign_flip(counts):
    # Each system flips as one block. Count permutations with their multiplicities.
    dist = Counter({0: 1})
    for count in counts:
        nxt = Counter()
        for key, n in dist.items():
            nxt[key+count] += n
            nxt[key-count] += n
        dist = nxt
    return sum(n for x,n in dist.items() if abs(x) >= abs(sum(counts))) / sum(dist.values())


def paired(sample, column):
    branches = sample.pivot(index=['id','phase'], columns='B', values=column)
    require(set(branches.columns) == {0,1}, 'Missing companion branch')
    require((branches.isna().sum(axis=1) != 1).all(), 'Unmatched endpoint')
    # Keep whole clusters so that four phases, including early handovers, carry equal weight.
    good = branches.dropna().astype(int)
    sizes = good.groupby(level=0).size()
    a = good.loc[good.index.get_level_values(0).isin(sizes[sizes == 4].index)]
    require(len(a) > 0, 'No complete systems for ' + column)
    u = (a[1]-a[0]).groupby(level=0).sum().to_numpy()
    n = len(u)
    boot = np.random.default_rng(57129).choice(u, (50000,n)).mean(axis=1)*25
    lo, hi = np.percentile(boot,[2.5,97.5]) if np.ptp(u) else (np.nan, np.nan)
    return dict(systems=n, pairs=len(a), incomplete_pairs_excluded=len(good)-len(a),
                without=int(a[0].sum()), withB=int(a[1].sum()),
                only0=int((a[0]>a[1]).sum()), only1=int((a[1]>a[0]).sum()),
                positive=int(sum(u>0)), negative=int(sum(u<0)),
                delta=25*u.mean(), lo=lo, hi=hi, p=sign_flip(u.tolist()))


def summarise(df):
    results = []
    for window in ('paired','shared'):
        for endpoint in ENDPOINTS:
            key = window+'_'+endpoint
            by_step = df.pivot(index='j', columns='step', values=key).dropna()
            changes = int((by_step.main != by_step.half).sum())
            for step in STEPS:
                sample = df[df.step == step]
                results.append(dict(window=window, endpoint=endpoint, step=step,
                                    **paired(sample, key), changed_branches=changes,
                                    compared_branches=len(by_step)))
    return pd.DataFrame(results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work', type=Path, default=HERE / 'work')
    p.add_argument('--out', type=Path, default=HERE / 'results')
    args = p.parse_args()
    meta = json.loads((args.work / 'run.json').read_text())
    raw = (args.work / 'ic.csv').read_bytes()
    require(sha256(raw).hexdigest() == meta['ic_sha256'], 'Changed initial conditions')
    ic = pd.read_csv(args.work / 'ic.csv')
    check_ic(ic)
    df = collect(args.work, ic)
    results = summarise(df)
    args.out.mkdir(parents=True, exist_ok=True)
    # All fields are numerical. Preserve original decimal strings across replays.
    (args.out / 'initial.tsv').write_bytes(raw.replace(b',', b'\t'))
    (args.out / 'run.json').write_text(json.dumps(meta, indent=2)+'\n')
    df.to_csv(args.out / 'branches.tsv', sep='\t', index=False)
    results.to_csv(args.out / 'tests.tsv', sep='\t', index=False)
    print(df.groupby(['step','B','trigger']).size().unstack(fill_value=0))
    print(results.round(5).to_string(index=False))


if __name__ == '__main__':
    main()
