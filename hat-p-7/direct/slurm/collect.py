"""Gather compact per-branch summaries on a compute node, preserving independent ensembles."""
import argparse
import csv
from pathlib import Path
import gzip
import io
import os

def stream_table(sink, keys, rows):
    with gzip.GzipFile(filename='', mode='wb', fileobj=sink, mtime=0) as compressed:
        with io.TextIOWrapper(compressed,encoding='utf-8',newline='') as output:
            w=csv.DictWriter(output, fieldnames=keys,delimiter='\t',lineterminator='\n')
            w.writeheader()
            w.writerows(rows)

def summary(folder):
    rows=[]
    def single(path):
        with path.open() as f:
            content=list(csv.DictReader(f,delimiter='\t'))
        if len(content)!=1 or int(path.parent.name)!=int(content[0]['j']):
            raise ValueError('Invalid branch record '+str(path))
        return dict(group=folder.name,snapshot=path.stem,**content[0])
    for branch in sorted(folder.glob('[0-9][0-9][0-9]')):
        if not (branch/'latest.tsv').exists(): continue
        # Freeze this branch before listing its immutable event and age files.
        # The writer commits latest immediately before age and terminal. Reject a
        # racing read if those files or the next checkpoint are being committed.
        for _ in range(4):
            last=single(branch/'latest.tsv')
            subset=[single(p) for p in sorted(branch.glob('*.tsv'))
                    if p.stem not in ('trace','latest')]
            subset=[r for r in subset if float(r['yr'])<=float(last['yr'])]
            names={r['snapshot'] for r in subset}
            if last['reason']=='age' and ('age'+last['yr']) not in names: continue
            if last['reason']=='terminal' and 'terminal' not in names: continue
            if last!=single(branch/'latest.tsv'): continue
            rows.extend(sorted(subset+[last],key=lambda r:r['snapshot']))
            break
        else:
            raise ValueError('Retry after checkpoint commit '+str(branch))
    return rows

def traces(folder, subset=None):
    for path in sorted(folder.glob('[0-9][0-9][0-9]/trace.tsv')):
        j=int(path.parent.name)
        if subset is not None and j not in subset: continue
        with path.open() as f:
            for r in csv.DictReader(f, delimiter='\t'):
                if None in r or None in r.values():
                    raise ValueError('Incomplete trace row in '+str(path))
                yield dict(group=folder.name, j=j, **r)

def collect(group, output, raw):
    folder=Path('runs')/group
    if not folder.is_dir():
        raise ValueError(f'Missing {folder}')
    rows=summary(folder)
    if not rows: raise ValueError(f'No summaries in {folder}')
    def emit(name, fields, rows):
        path=output/(group+'_'+name+'.tsv.gz')
        tmp=path.with_suffix('.part')
        with tmp.open('wb') as f:
            stream_table(f,fields,rows)
        os.replace(tmp,path)
        print(path, path.stat().st_size)
    emit('snapshots',list(rows[0]),rows)
    if raw:
        latest=[r for r in rows if r['snapshot']=='latest']
        targets={int(r['j']) for r in latest if float(r['t_HJ'])>=0 or float(r['t_compact'])>=0}
        targets|={j^1 for j in targets}
        if raw=='all': targets=None
        if targets is None or targets:
            keys=list(next(traces(folder,targets)))
            emit('traces',keys,traces(folder,targets))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='+')
    p.add_argument('--traces',choices=['selected','all'])
    p.add_argument('--out',type=Path,default=Path('export'))
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for group in args.groups:
        collect(group,args.out,args.traces)
