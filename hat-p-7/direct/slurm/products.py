"""Small, auditable science products. Raw traces and checkpoints stay on the cluster."""
from pathlib import Path
import argparse
import csv
import os

from collect import stream_table


def finish(name, records, directory):
    if not records: return
    dest=directory/(name+'.tsv.gz')
    tmp=dest.with_suffix('.part')
    with tmp.open('wb') as f:
        stream_table(f,list(records[0]),records)
    os.replace(tmp,dest)
    print(dest,len(records),dest.stat().st_size)


def complete_rows(path,live):
    with path.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if None in r or None in r.values():
                if live: break
                raise ValueError('Invalid trace '+str(path))
            yield r


def split(out,live):
    records=[]
    for path in sorted(Path('continuations').glob('*.tsv')):
        name=path.stem
        group,idx,label,n=name.split('_')
        anchor=Path('export/anchors')/(name.rsplit('_',1)[0]+'.txt')
        top=anchor.read_text().splitlines()[0].split()
        first=float(top[7])
        assert int(top[0])==int(idx)
        rows=list(complete_rows(path,live))
        for i,r in enumerate(rows):
            t=float(r['yr'])
            assert r['resolution']==n and int(r['j'])==int(idx)
            # Preserve each reporting age, pre-registered overlap and last interval.
            # Store 20 kyr samples and any warning or interruption.
            if (i==len(rows)-1 or r['reason']!='sample' or t%20_000==0
                or min(abs(t-first-d) for d in [1000,5000,10000])<1.e-7):
                records.append(dict(group=group,segment=label,t_HJ=first,**r))
    finish('continuations',records,out)


def paths(groups,out,live):
    # Retain a small reproducible timeline for each candidate and its paired control.
    # Retain every threshold crossing, each marked endpoint, the local minima and
    # a dense window around the first HJ event.
    stats=[]; selected=[]; events=[]
    for group in groups:
        folder=Path('runs')/group
        targets=set()
        first={}
        for s in folder.glob('[0-9][0-9][0-9]/latest.tsv'):
            row=next(complete_rows(s,False))
            if float(row['t_HJ'])>=0 or float(row['t_compact'])>=0:
                j=int(row['j'])
                targets.add(j);targets.add(j^1)
                first[j]=float(row['t_HJ'])
        for path in sorted(folder.glob('[0-9][0-9][0-9]/trace.tsv')):
            j=int(path.parent.name)
            rows=list(complete_rows(path,live))
            if not rows: continue
            t0=first.get(j,-1)
            times=[float(r['yr']) for r in rows]
            assert all(x<=y+1.e-6 for x,y in zip(times,times[1:]))
            keep={0,len(rows)-1}
            for field in ['q','d','qc','dmin','qmin','qcmin']:
                idx=min(range(len(rows)),key=lambda i:float(rows[i][field]))
                keep.update(range(max(0,idx-2),min(len(rows),idx+3)))
            mask=0
            for k,r in enumerate(rows):
                event=int(r['mask'])
                if event>0:
                    assert mask & event == 0,(path,k,event)
                    mask|=event
                    events.append(dict(group=group,j=j,**r))
                    keep.update(range(max(0,k-2),min(len(rows),k+3)))
                if event<0 or k%10==0 or (t0>=0 and abs(times[k]-t0)<20000):
                    keep.add(k)
            if j in targets:
                selected.extend(dict(group=group,j=j,**rows[k]) for k in sorted(keep))
            stats.append(dict(group=group,j=j,rows=len(rows),last=times[-1],mask=mask,
                              peak_dL_Lb=max(float(r['dL_Lb']) for r in rows),
                              final_dL_Lb=rows[-1]['dL_Lb'],final_d=rows[-1]['d'],
                              final_dc=rows[-1]['dc'],final_a=rows[-1]['a'],final_e=rows[-1]['e'],
                              final_psi=rows[-1]['psi'],raw_bytes=path.stat().st_size))
    finish('traces',selected,out)
    finish('events',events,out)
    finish('traces_audit',stats,out)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='*')
    p.add_argument('--live',action='store_true')
    p.add_argument('--split',action='store_true')
    p.add_argument('--out',type=Path,default=Path('export'))
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    if args.split: split(args.out,args.live)
    if args.groups: paths(args.groups,args.out,args.live)
