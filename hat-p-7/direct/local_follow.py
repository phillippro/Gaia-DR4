"""Optional local all-mass continuations. Does not connect to a cluster.

Run from direct after build.sh, build_allmass.py and fixed_bodies.py. Keep
the local science records separate from the cluster evidence. The integration
time limit applies to the entire worker pool, including any return to IAS15.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'work/local_full'
PROGRADE=(13,110,111,147)
# The longer 13/32 run is in the cluster ledger. These seven are disjoint.
DEFAULT=['111/32','13/16','147/32','110/32','111/16','147/16','110/16']


def checksum(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def names(pair):
    j,m=map(int,pair.split('/'))
    assert j in PROGRADE and m in (16,32)
    return j,m


def last(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))[-1]


def copy_once(src,dst):
    dst.parent.mkdir(exist_ok=True,parents=True)
    if dst.exists():
        assert checksum(src)==checksum(dst),dst
    else:
        shutil.copyfile(src,dst)


def setup():
    for d in ('continuations','runs','export/anchors','logs'):
        (RAW/d).mkdir(parents=True,exist_ok=True)
    files=[ROOT/'inputs/states.txt',ROOT/'work/direct']
    files.extend(ROOT/'work'/exe for exe in ('allmass/bridge','allmass/handoff',
                                              'fixed3/compact','fixed4/compact'))
    for j in PROGRADE:
        name=f'full_{j:03d}_check.txt'
        anchor=ROOT/'results/anchors'/name
        top=anchor.read_text().split()
        assert (int(top[0]),int(top[1]),float(top[5]),float(top[6]),int(top[8]),int(top[9]))==(
            j,3+j%2,1.e-8,1.e4,-1,1)
        copy_once(anchor,RAW/'export/anchors'/name)
        files.append(anchor)
    digests={str(p.relative_to(ROOT)):checksum(p) for p in files}
    manifest=RAW/'run.json'
    if manifest.exists():
        assert json.loads(manifest.read_text())==digests,'Do not mix multiple builds in a restart'
    else:
        manifest.write_text(json.dumps(digests,sort_keys=True,indent=2)+'\n')


def follow(pair,until,target=2_000_000):
    j,m=names(pair)
    key=f'full_{j:03d}'
    anchor=RAW/'export/anchors'/f'{key}_check.txt'
    prefix=RAW/'continuations'/f'{key}_check_{m}'
    series=prefix.with_suffix('.tsv')
    tree=RAW/'runs'/f'bridgefull{m}'
    guard=RAW/'export/anchors'/f'{key}_guard{m}.txt'
    folder=tree/f'{j:03d}'
    log=RAW/'logs'/f'{key}_{m}.log'
    def remaining():
        return max(0,int(until-time.monotonic()))
    def run(exe,*args):
        payload=[str(ROOT/'work'/exe),*map(str,args)]
        with log.open('a') as f:
            print('Run',' '.join(payload).replace(str(ROOT)+'/',''),file=f,flush=True)
            subprocess.run(payload,cwd=ROOT,stdout=f,stderr=f,check=True)
    def describe(record):
        return pair,record.get('state','split'),record['reason'],record['yr']
    prior=last(series) if series.exists() else None
    if prior is not None and float(prior['yr'])>=target:
        return describe(prior)
    if prior is None or prior['reason'] in ('sample','budget','anchor','end'):
        if remaining()<15: return pair,'unobserved','budget','-'
        run(f'fixed{3+j%2}/compact',anchor,prefix,target,m,remaining())
        prior=last(series)
    if prior['reason'] in ('end','budget') or remaining()<15:
        return describe(prior)
    # The first split leg is the only one used here. All guard outcomes
    # are determined by the original all-mass IAS15 driver.
    assert prior['reason'] in ('guard_b','guard_c','guard_B','midpoint_failed')
    tree.mkdir(exist_ok=True)
    if not guard.exists():
        run('allmass/handoff',anchor,prefix.with_suffix('.bin'),guard)
    if not folder.exists():
        run('allmass/bridge',guard,tree)
    row=last(folder/'latest.tsv')
    assert int(row['j'])==j and int(row['gr'])==1
    if row['state']=='active' and float(row['yr'])<target and remaining()>=15:
        run('direct',j,tree,target,remaining(),0,'1e-8',10000,1)
        row=last(folder/'latest.tsv')
    return describe(row)


def export(out):
    """Use exactly the cluster extraction rules on the local output tree."""
    out=out.resolve()
    d=RAW/'export'
    subprocess.run([sys.executable,str(ROOT/'slurm/products.py'),'--split'],cwd=RAW,check=True)
    copy_once(d/'continuations.tsv.gz',out/'local_continuations.tsv.gz')
    groups=sorted((RAW/'runs').glob('bridgefull*'))
    for group in groups:
        subprocess.run([sys.executable,str(ROOT/'slurm/collect.py'),group.name],cwd=RAW,check=True)
        target=group.name+'_snapshots.tsv.gz'
        copy_once(d/target,out/('local_'+target))
    if groups:
        from endpoints import local_export
        local_export(RAW,ROOT/'work/endpoints',[p.name for p in groups],d/'endpoints.tsv.gz')
        copy_once(d/'endpoints.tsv.gz',out/'local_endpoints.tsv.gz')
    for p in (d/'anchors').glob('*_guard*.txt'):
        copy_once(p,out/'anchors'/p.name)
    copy_once(RAW/'run.json',out/'local_build.json')


def integrate(pairs,workers,seconds,target=2_000_000,first=1_000_000):
    """Queue every earlier comparison before extensions. A state has one writer."""
    assert 0<first<=target and 0<workers<=5 and len(set(map(names,pairs)))==len(pairs)
    start=time.monotonic()
    deadline=start+seconds
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(follow,pair,deadline,first) for pair in pairs]
        extensions=[]
        for job in as_completed(jobs):
            rec=job.result()
            print(round(time.monotonic()-start,1),*rec,flush=True)
            # A restart may already be past the first milestone, either in a
            # split step or at a guard with a separate IAS15 checkpoint.
            # follow() checks the latter's state before advancing it.
            if (target>first and rec[3]!='-' and first<=float(rec[3])<target
                    and rec[2]!='terminal' and deadline-time.monotonic()>=15):
                extensions.append(pool.submit(follow,rec[0],deadline,target))
        for job in as_completed(extensions):
            print(round(time.monotonic()-start,1),*job.result(),flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--target',type=int,choices=(1000000,2000000),default=2000000)
    p.add_argument('--budget',type=int,help='wall time of this invocation in seconds')
    p.add_argument('--export',type=Path,help='collect completed jobs only, into this directory')
    p.add_argument('pairs',nargs='*',default=DEFAULT)
    a=p.parse_args()
    if a.export:
        export(a.export)
    else:
        if not a.budget or a.budget<15 or not 1<=a.workers<=5:
            p.error('Set a positive wall allowance and 1 to 5 workers')
        if len(set(map(names,a.pairs)))!=len(a.pairs): p.error('Duplicate task')
        setup()
        integrate(a.pairs,a.workers,a.budget,a.target)
