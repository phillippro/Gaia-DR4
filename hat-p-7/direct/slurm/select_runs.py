"""Read-only helper for preparing a non-overlapping continuation array specification."""
import argparse
import csv
import gzip
from itertools import groupby
from pathlib import Path
import account


def compact_spec(ids):
    result=[]
    for _,items in groupby(enumerate(sorted(ids)),key=lambda a:a[1]-a[0]):
        group=[v for i,v in items]
        result.append(f'{group[0]}-{group[-1]}' if len(group)>1 else str(group[0]))
    return ','.join(result)


def eligible(group,file,when,why,ledger):
    log={r[0]:r[1] for r in csv.reader(ledger.read_text().splitlines(),delimiter='|')}
    most_recent={}
    for job in account.jobs():
        if job['group']!=group: continue
        for branch in account.expand(job['array']):
            most_recent[int(branch[1:])]=log.get(job['job']+branch,'MISSING')
    with gzip.open(file,'rt') as f:
        rows=[r for r in csv.DictReader(f,delimiter='\t') if r['snapshot']=='latest']
    assert sorted(int(r['j']) for r in rows)==list(range(192))
    ids=[]
    for r in rows:
        j=int(r['j'])
        if r['state']!='active' or r['reason']!=why: continue
        if when is not None and float(r['yr'])!=when: continue
        assert most_recent[j]=='COMPLETED',(j,most_recent.get(j))
        ids.append(j)
    return ids


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('group')
    p.add_argument('--age',type=float)
    p.add_argument('--reason',default='age')
    p.add_argument('--folder',type=Path,default=account.HERE.parent/'results')
    args=p.parse_args()
    ledger=account.HERE.parent/'results'/'sacct.psv'
    found=eligible(args.group,args.folder/(args.group+'_snapshots.tsv.gz'),args.age,args.reason,ledger)
    print(len(found),compact_spec(found))
