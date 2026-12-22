"""Optional extension of *public* OpenOrbit on 200,000 test series.
Run from project root. Uses the same 2048 test fits already measured.
--part 0..255 assigns all remaining slots to disjoint resumable jobs.
--merge validates completeness, without loading any compiled dependency.
"""
from pathlib import Path
import argparse,json,csv,hashlib,os,itertools
D=Path(__file__).resolve().parent;ROOT=D.parent
OUT=D/'parts'
def read(p):
    with open(p,newline='') as h:yield from csv.DictReader(h)
def configs():return [r for r in read(ROOT/'benchmark/layout.csv') if r['split']=='test']
def slots(ix):
    r=configs()[ix//4];m=int(r['n_per_type'])
    return r['source_id'],m,range(8+ix%4,m,4)
def filename(ix):return OUT/f'job_{ix:03d}.csv'
def checklayout():
    t=configs();assert len(t)==64
    for i,r in enumerate(t):
        m=int(r['n_per_type'])
        assert sorted(itertools.chain(*(slots(4*i+j)[2] for j in range(4))))==list(range(8,m))
    assert sum(4*len(slots(i)[2]) for i in range(256))==197952
def work(ix,stop):
    if not 0<=ix<256:raise ValueError('Invalid array index')
    sid,m,nums=slots(ix)
    OUT.mkdir(exist_ok=True)
    import run
    from draws import make
    import numpy as np
    d=json.loads((ROOT/'newtest/SB.json').read_text())[sid];z=make(d)
    path=filename(ix)
    sha=lambda i:hashlib.sha256(np.asarray(z['Y'][i],dtype='<f8').tobytes()).hexdigest()
    done=set()
    if path.exists():
        for r in read(path):
            i=int(r['trial']);k,a=divmod(i,m)
            assert r['source_id']==sid and int(r['slot'])==a and a in nums and k==int(r['kind']) and i not in done
            assert r['y_sha256']==sha(i) and r['in_catalog'] in ('0','1') and not r['error']
            done.add(i)
    n=0
    with path.open('a',newline='') as h:
        w=csv.DictWriter(h,fieldnames=run.OUT+run.FIT)
        if h.tell()==0:w.writeheader()
        for a in nums:
            for k in range(4):
                i=k*m+a
                if i in done:continue
                row=dict(source_id=sid,trial=i,kind=k,slot=a,y_sha256=sha(i))
                row.update({key:z[key][i] for key in ('period','ecc','snr')})
                row.update(run.solve(d,z['Y'][i]))
                w.writerow(row);h.flush()
                n+=1
                if stop and n>=stop:return
def merge():
    dst=D/'full_test.csv';temp=dst.with_suffix('.tmp')
    expected={r['source_id']:int(r['n_per_type']) for r in configs()}
    seen=set();w=None
    with temp.open('w',newline='') as h:
        for path in [D/'fits.csv']+[filename(i) for i in range(256)]:
            for r in read(path):
                sid=r['source_id']
                if sid not in expected and path.name=='fits.csv':continue
                m=expected[sid];i=int(r['trial']);k=int(r['kind']);a=int(r['slot'])
                assert i==k*m+a and 0<=a<m and 0<=k<4 and (sid,i) not in seen
                assert r['in_catalog'] in ('0','1') and not r['error'] and len(r['y_sha256'])==64
                seen.add((sid,i))
                if w is None:w=csv.DictWriter(h,fieldnames=list(r));w.writeheader()
                w.writerow(r)
        assert len(seen)==200000
    os.replace(temp,dst)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--part',type=int)
    p.add_argument('--merge',action='store_true')
    p.add_argument('--stop-after',type=int)
    a=p.parse_args();checklayout()
    if a.part is not None:work(a.part,a.stop_after)
    elif a.merge:merge()
    else:print('256 disjoint jobs, 197952 remaining test rows')
