"""Account for terminal tasks by elapsed core-seconds and reserve full time for pending tasks."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
LIMIT = 300*3600
FINAL = {'COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED'}


def expand(spec):
    if spec=='-':
        return ['']
    indices = []
    for chunk in spec.split(','):
        pair = chunk.split('-')
        indices.extend(range(int(pair[0]),int(pair[-1])+1))
    assert len(set(indices))==len(indices)
    return ['_'+str(k) for k in indices]


def jobs():
    with (HERE/'jobs.tsv').open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def command():
    if any(not row['job'].isdigit() for row in jobs()):
        raise SystemExit('Published run labels are for offline comparison only.')
    ids=','.join(row['job'] for row in jobs())
    return ('sacct -X --array -j '+ids+' -n -P --format=JobID%40,State%30,ElapsedRaw,AllocCPUS,CPUTimeRaw,TimelimitRaw,ExitCode,Start,End,JobName%28')


def account(path, extra_tasks=0, minutes=0):
    lines = [r.strip().split('|') for r in path.read_text().splitlines() if r.strip()]
    data={}
    for r in lines:
        if r[0] in data:
            # sacct can print a zero-resource, not-yet-started array placeholder
            # as well as the freshly scheduled task. Reserve its full time once.
            a,b=sorted([r,data[r[0]]],key=lambda row:row[1])
            assert a[1:5]==['PENDING','0','0','0'] and a[7]=='Unknown', (a,b)
            assert b[1]=='RUNNING' and b[3]=='1' and a[5]==b[5], (a,b)
            r=b
        data[r[0]]=r
    charged, reserved, known = 0,0,set()
    for row in jobs():
        job=row['job']
        elapsed, held, counts=0,0,Counter()
        for suffix in expand(row['array']):
            key=job+suffix
            known.add(key)
            bound=int(row['limit_min'])*60
            if key not in data:
                held+=bound
                counts['MISSING']+=1
                continue
            _,status,seconds,cpus,used,limit,exitcode,*other=data[key]
            status=status.split()[0].rstrip('+')
            assert int(cpus)<=1 and bound==int(limit)*60, data[key]
            elapsed+=int(used)
            if status not in FINAL:
                held+=max(0,bound-int(used))
            counts[status]+=1
            if status=='COMPLETED': assert exitcode=='0:0', data[key]
        charged+=elapsed
        reserved+=held
        print(job,row['group'],dict(counts),f'elapsed {elapsed/3600:.3f} h  reserved {held/3600:.3f} h')
    assert not (set(data)-known), set(data)-known
    extra=extra_tasks*minutes*60
    print(f'Total elapsed {charged/3600:.3f} core-h, including reservations {(charged+reserved)/3600:.3f} core-h')
    print(f'With proposed tasks {(charged+reserved+extra)/3600:.3f} core-h, headroom {(LIMIT-charged-reserved-extra)/3600:.3f} core-h')
    if charged+reserved+extra>LIMIT:
        raise SystemExit('Insufficient core-hours')
    return charged,reserved


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--command',action='store_true')
    p.add_argument('--check',nargs=2,metavar=('TASKS','MINUTES'),type=int,default=(0,0))
    p.add_argument('--file',type=Path,default=HERE.parent/'results'/'sacct.psv')
    args=p.parse_args()
    if args.command: print(command())
    else: account(args.file,*args.check)
