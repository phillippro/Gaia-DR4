"""Deterministic G<16 parent and mass-template selection. No injected outcomes used."""
from pathlib import Path
from collections import defaultdict,Counter
import json,csv,argparse,gzip,hashlib,random
D=Path(__file__).resolve().parent;R=D.parent
def read(p):
    return list(csv.DictReader(p.open()))
def write(p,ls):
    with p.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(ls[0]));w.writeheader();w.writerows(ls)
def obs(path=R/'field'):
    if (path/'SB.json.gz').exists():
        with gzip.open(path/'SB.json.gz','rt') as f:return json.load(f)
    return json.loads((path/'SB.json').read_text())
def build(catalog,out):
    rows=read(catalog)
    prior={z['source_id'] for z in read(R/'epoch/split.csv')+read(R/'newtest/selection.csv')}
    parts=defaultdict(list)
    for r in rows:
        assert float(r['G'])<16
        if r['usable']=='True' and r['source_id'] not in prior:
            parts[(r['region'],int(r['g_bin']))].append(r)
    eligible={i:[] for i in range(4)};qc=[];details=[]
    for (region,b),stars in sorted(parts.items()):
        stars.sort(key=lambda x:int(x['random_index']))
        pool=stars
        cand=[r for r in pool if r['valid']=='True' and r['method']=='FLAME']
        for j,r in enumerate(cand):eligible[b].append((j,int(r['random_index']),r))
        qc.append(dict(region=region,g_bin=b,usable=len(stars),mass_screen=len(pool),
           tap_available=sum(r['tap_status']!='not_queried' for r in pool),FLAME_qualified=len(cand)))
    for b in range(4):
        # Assign 500 signal geometries per period x mass cell. Globally balanced
        # reuse of ALL qualified hosts in the stratum, never rank by outcome.
        hosts=sorted([v[2] for v in eligible[b]],key=lambda r:int(r['random_index']))
        if not hosts:raise ValueError('empty G bin '+str(b))
        seq=list(range(25));random.Random(146105+b).shuffle(seq)
        allocation=defaultdict(list)
        for j,cell in enumerate(seq):
            for pos in range(500*j,500*(j+1)):
                allocation[pos%len(hosts)].append(cell)
        sizes=[len(allocation[j]) for j in range(len(hosts))]
        assert min(sizes)>0 and max(sizes)-min(sizes)<=1
        for j,r in enumerate(hosts):
            details.append(dict(**r,n_geom=len(allocation[j]),cells=' '.join(map(str,allocation[j]))))
        print(b,len(hosts),min(sizes),max(sizes))
    assert len({r['source_id'] for r in details})==len(details)
    assert sum(r['n_geom'] for r in details)==50000
    write(out/'quality.csv',qc);write(out/'layout.csv',details)
    print('Parent',len(rows),'usable',sum(len(t) for t in parts.values()),'distinct',len(details))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--catalog',type=Path,default=R/'host/hosts.csv')
    ap.add_argument('--out',type=Path,default=D)
    args=ap.parse_args();args.out.mkdir(exist_ok=True,parents=True);build(args.catalog,args.out)
