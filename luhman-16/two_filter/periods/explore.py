"""Create a self-contained interactive period lookup from the released summary tables."""
import argparse
import json
from pathlib import Path
from summarize import DATA, HERE, LAWS, MAIN, key, primary, read


def value(x):
    return float(x) if x else None


def dataset(root):
    grid = {(int(r['id']),r['host']):r for r in read(root/'grid.tsv')}
    limits = {key(r):r for r in read(root/'limits.tsv') if primary(r)}
    bench = {key(r):r for r in read(root/'benchmark.tsv') if primary(r)}
    out = []
    for idx in sorted({i for i,h in grid}):
        pair = []
        for h in 'AB':
            g = grid[idx,h]
            details = []
            for law in LAWS:
                k = 'joint',0.,idx,h,law
                row,b = limits[k],bench[k]
                metrics = [[value(row[name+x]) for x in ('','_lo','_hi')] for name in MAIN]
                details.append(metrics+[int(b['recovered'])/int(b['n'])])
            pair.append(dict(axis=float(g['axis_au']),guard=value(g['guard_mj']),
                             robust=value(g['robust_blind_mj']),status=g['robust_benchmark'],
                             details=details,n=int(g['n'])))
        out.append(dict(p=float(g['period_d']),star=pair))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,default=DATA)
    ap.add_argument('--out',type=Path,default=HERE/'work/period-limits.html')
    args = ap.parse_args()
    doc = dataset(args.results)
    page = (HERE/'viewer.html').read_text(encoding='utf-8')
    if len(doc)!=1008 or page.count('/*PERIOD_DATA*/[]')!=1:
        raise ValueError('Incomplete study or template')
    payload = json.dumps(doc,separators=(',',':'),allow_nan=False)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(page.replace('/*PERIOD_DATA*/[]',payload),encoding='utf-8')
    print(args.out.resolve())


if __name__=='__main__':
    main()
