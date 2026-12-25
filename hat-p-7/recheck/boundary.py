"""Revisit both members of every pair whose WHFast routing changed at half step."""
import argparse
import json
import multiprocessing as mp
from pathlib import Path

import pandas as pd
import rebound

from compare import HERE, STEPS, check_ic, history, require
from screen_kpf import BATCH, COLUMNS, digest, integrate, worker_setup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, default=HERE / 'work')
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    root = args.work.resolve()
    meta = json.loads((root / 'run.json').read_text())
    require(meta['ic_sha256'] == digest(root / 'ic.csv') and
            meta['screen_sha256'] == digest(BATCH / 'screen.py') and
            meta['rebound'] == rebound.__version__, 'Baseline inputs or solver changed')
    ic = pd.read_csv(root / 'ic.csv')
    check_ic(ic)
    tables = {step: pd.read_csv(root / step / 'screen.csv').set_index('j').sort_index()
              for step in STEPS}
    main, half = tables['main'].trigger, tables['half'].trigger
    require(main.index.equals(pd.RangeIndex(192)) and main.index.equals(half.index),
            'Expected all branches at both steps')
    changed = main.index[(main != half) & main.isin(['end','switch']) & half.isin(['end','switch'])]
    ids = sorted(set(changed) | {j ^ 1 for j in changed})
    if not ids:
        print('No route changes to recheck')
        return
    folder = root / 'quarter'
    folder.mkdir()
    jobs = [(j, .03125, 'quarter') for j in ids]
    with mp.get_context('spawn').Pool(min(len(ids), 6), worker_setup, (root,)) as pool:
        results = pool.map(integrate, jobs)
    q = pd.DataFrame([row+[err] for row,err in results], columns=COLUMNS+['error'])
    q.to_csv(folder / 'screen.csv', index=False)
    tables['quarter'] = q.set_index('j')
    rows = []
    for step, frame in tables.items():
        for row in frame.loc[ids].reset_index().itertuples():
            v = history(root / step, row) if row.t0>0 else None
            rows.append(dict(j=row.j, system=row.id, phase=row.phase, B=row.B,
                             changed_route=int(row.j in changed), step=step,
                             trigger=row.trigger, last_yr=row.t0, drift=row.drift,
                             max_e_full_screen=v[:,2].max() if v is not None else None))
    result = pd.DataFrame(rows).sort_values('j', kind='stable')
    args.out.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out / 'boundary.tsv', sep='\t', index=False)
    print(result.to_string(index=False))


if __name__ == '__main__':
    main()
