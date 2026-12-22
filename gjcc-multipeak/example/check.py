"""Run python -B example/check.py from the project root. Requires a trusted model bundle.
These are archived outputs on unmodified Gaia records, not confirmed orbital solutions.
"""
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
# Values from the complete 0.5 real-data run. Keep decimal source IDs as strings.
FLAGS = ('oo', 'v4_deploy', 'v5_deploy', 'multi', 'primary_origin')
NUMBERS = ('oo_period', 'v4_period', 'v5_period', 'v4', 'v5', 'v5_rel')
EXPECTED = {
    '2116691932242917888': (
        ('1', 'True', 'True', 'True', 'refit_raw'),
        (1139.1322916420131, 1141.2362749344954, 1139.1322710674547,
         9.172570301556291, 9.02390919246502, 0.9992364040821248)),
    '2900376472800108928': (
        ('0', 'True', 'True', 'True', 'old_clean'),
        (267.9909174886392, 267.9909174886392, 267.76421873816827,
         7.25858084144379, 7.21142620256614, 0.9951464501654109)),
    '612763705675273856': (
        ('1', 'True', 'True', 'True', 'old_raw'),
        (111.08444825459408, 111.08444825459408, 111.08444951189544,
         8.989589298198947, 8.951983942268944, 0.9992006711662729)),
    '5989227994750327040': (
        ('0', 'False', 'False', 'False', 'old_raw'),
        (None, 172.27999977207276, 172.27999977207276,
         -1.0333809964526879, -1.0315143321890385, 0.1404219114258586)),
}


def main():
    with TemporaryDirectory(prefix='gaia-smoke-', dir=ROOT/'example') as td:
        out = Path(td)/'predictions.csv'
        subprocess.run([sys.executable, '-B', 'multi/observed.py', '--jobs', '1',
                        '--data', 'example/SB.json.gz', '--out', str(out)],
                       cwd=ROOT, check=True)
        with out.open(newline='') as f:
            rows = list(csv.DictReader(f))
        with out.with_name('predictions_skipped.csv').open(newline='') as f:
            if list(csv.DictReader(f)):
                raise ValueError('An example source was skipped')
    if len(rows) != len(EXPECTED) or {r['source_id'] for r in rows} != set(EXPECTED):
        raise ValueError('Missing, unexpected or duplicated source IDs')
    for row in rows:
        sid = row['source_id']
        flags, numbers = EXPECTED[sid]
        if row['oo_error'] or tuple(row[k] for k in FLAGS) != flags:
            raise ValueError(f'Unexpected decisions or fit error for {sid}')
        for key, value in zip(NUMBERS, numbers):
            actual = row[key]
            valid = (actual == '' if value is None else
                     math.isclose(float(actual), value, rel_tol=1e-6, abs_tol=1e-8))
            if not valid:
                raise ValueError(f'{sid} {key} expected {value}, got {actual}')
        if row['multi'] == 'True':
            n = sum(k.startswith('r_') and float(v) >= 0 for k, v in row.items())
            if n != 15:
                raise ValueError(f'{sid} expected 15 ranked candidates, got {n}')
    print('Offline example passed. Verified four sources, three detections and one non-detection.')


if __name__ == '__main__':
    main()
