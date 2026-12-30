"""Reconstruct the large, omitted lens curves using the supplied draws.

Run from the project root with VBMicrolensing installed or tmp/vbm.so built.
Workers are separate processes. Each solver instance is single-threaded.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SMC = [label + '_' + str(seed) for label, start, n in
       [('base', 651, 4), ('joint', 811, 4), ('wide', 781, 3), ('widejoint', 891, 3)]
       for seed in range(start, start+n)]
IMPORTANCE = list(range(901, 913))
FILES = ['curves_' + key + '.npz' for key in SMC] + [
    'importance_' + str(n) + '.npz' for n in IMPORTANCE]


def restore(jobs=1):
    if jobs < 1:
        raise ValueError('jobs must be positive')
    if list((ROOT/'results').glob('smc_*.npz')):
        raise RuntimeError('Found new SMC draws. Use a fresh copy to rebuild the reference curves.')
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0')
    for name in ['VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
                 'OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
        env[name] = '1'
    for directory in ['tmp', 'logs', 'results']:
        (ROOT/directory).mkdir(exist_ok=True)
    def worker(item):
        name, args = item
        log = ROOT/'logs'/('restore_'+name+'.txt')
        with log.open('w') as f:
            code = subprocess.call([sys.executable,'-B','-u', *args],
                                   cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
        if code:
            raise RuntimeError('Curve reconstruction failed. See ' + str(log))
        print('Rebuilt', name, flush=True)
    tasks = [(key, ['src/refine.py',key]) for key in SMC]
    tasks += [('importance_'+str(s), ['src/importance.py','--restore',str(s)])
              for s in IMPORTANCE]
    # One initial job makes missing solver dependencies fail promptly.
    worker(tasks[0])
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(worker, tasks[1:]))
    if not all((ROOT/'results'/file).is_file() for file in FILES):
        raise RuntimeError('Incomplete curve set')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    restore(parser.parse_args().jobs)
