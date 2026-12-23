"""Build a portable, offline viewer for the joint and Gaia-only injection tables."""
import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path

DIR = Path(__file__).resolve().parent


def read(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def dataset(folder):
    curves = defaultdict(dict)
    for row in read(folder/'limits.tsv'):
        key = row['period_d']
        if row['host'] not in curves[key]:
            curves[key][row['host']] = {}
        curves[key][row['host']][row['law']] = {
            metric: [float(row[metric+suffix]) if row[metric+suffix] else None
                     for suffix in ('', '_lo', '_hi')]
            for metric in ('blind95','pc95')}
        curves[key][row['host']][row['law']]['cells'] = []
    for r in read(folder/'recovery.tsv'):
        cells = curves[r['period_d']][r['host']][r['law']]['cells']
        cells.append([float(r['mass_mj'])]+[int(r[k]) for k in
                      ('trials','recovered','above_constrained','wrong_host','alias')])
    for data in curves.values():
        for values in data.values():
            a, b = (values[k]['cells'] for k in ('cluster','mixture'))
            if [x[0] for x in a]!=[x[0] for x in b] or .179275 not in [x[0] for x in a]:
                raise ValueError('Mismatched mass grids')
    return curves


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=DIR/'results')
    parser.add_argument('--out', type=Path, default=DIR/'work'/'mass-limits.html')
    args = parser.parse_args()
    data = dict(joint=dataset(args.results), gaia=dataset(args.results/'gaia'))
    payload = json.dumps(data, separators=(',',':'), allow_nan=False).replace('<','\\u003c')
    template = (DIR/'viewer.html.in').read_text(encoding='utf-8')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(template.replace('/*DATA*/', payload), encoding='utf-8')


if __name__=='__main__':
    main()
