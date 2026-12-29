"""Definitions shared by the exporter, independent checks and figures (stdlib)."""
import csv
import gzip
from pathlib import Path
from statistics import median
from math import log10
from make_controls import design
from extra import extra_design

HERE = Path(__file__).resolve().parent
OUT = HERE / 'output'
BANDS = ['G','g','r','i','Ha','W1','W2']
FAMILIES = {
    'M1':'Radioactivity', 'M2':'Magnetar', 'M3':'Steady wind',
    'M4':'Two zones, free gap', 'M5':'Wind + radioactivity',
    'M4c':'Touching zones', 'M3e':'Evolving efficiency',
    'M1t':'Radioactivity, trapped', 'M2t':'Magnetar, trapped',
    'M5t':'Wind + radioactivity, trapped'}
CASES = ['reference','high_resolution','optical','D34.8','D53.2','wide_errors','cooler_late','block']
HELD_PAIRS=[(0,m) for m in range(1,6)]+[(5,4),(6,3)]

def runs():
    def entry(tag,mode,m,r,seed,n,steps,task):
        key=f'{tag}_{mode}_{m}_{r}'
        case=('block' if tag=='hold' else 'high_resolution' if r>=3 else
              'wide_errors' if mode in (3,9,10) else 'cooler_late' if mode in (8,11,12)
              else 'optical' if mode in (1,13,14) else 'D34.8' if mode in (2,15,16)
              else 'D53.2' if mode in (4,17,18) else 'reference')
        suffix=('c' if mode in (5,9,11,13,15,17) else 'e' if mode in (6,10,12,14,16,18)
                else 't' if mode==7 else '')
        return dict(run=key,case=case,family='M'+str(m)+suffix,mode=mode,model=m,
                    rep=r,seed=seed,n=n,steps=steps,task=task)
    for i in range(75):
        yield entry('run',(i//5)%5,1+i%5,i//25,2026122900+7919*i,4096,24,i%5+5*(i//25))
    for task,mode,m,r,seed,n,steps in design():
        yield entry('run',mode,m,r,seed,n,steps,task)
    for task,mode,m,r,seed,n,steps in extra_design():
        yield entry('run',mode,m,r,seed,n,steps,task)
    for task,(mode,m) in enumerate(HELD_PAIRS):
        for r in range(3):
            yield entry('hold',mode,m,r,3200000000+7919*(task*10+r),4096,24,task)

def read(path):
    path=Path(path)
    with (gzip.open(path,'rt',newline='') if path.suffix=='.gz' else path.open(newline='')) as f:
        return list(csv.DictReader(f))

def write(path,rows):
    from io import StringIO
    buf=StringIO(newline='')
    out=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    data=buf.getvalue().encode()
    if path.suffix=='.gz':
        with path.open('wb') as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0) as gz:
            gz.write(data)
    else:
        path.write_bytes(data)

def held(o):
    return int(o['band'])<5 and 300<=float(o['day'])<=650

def observed_ratio(data,band):
    points=sorted((float(d['day']),float(d['flux'])) for d in data if held(d) and d['channel']==band)
    def at(x):
        for (a,y),(b,z) in zip(points,points[1:]):
            if a<=x<=b:
                return y+(x-a)*(z-y)/(b-a)
        raise ValueError(x)
    return at(518.)/at(351.)

def errors(data,pred):
    # Absolute differences of magnitude-equivalent log fluxes, including the
    # RP line. Unit-invariant. Equal weight for each of the 52 held-out rows.
    values={b:[] for b in BANDS[:5]}
    for r in pred:
        d=data[int(r['i'])]
        values[d['channel']].append(2.5*log10(float(r['q50'])/float(d['flux'])))
    diffs=sum(values.values(),[])
    return dict(med_abs_mag=median(map(abs,diffs)),med_signed_mag=median(diffs),
                **{b+'_abs_mag':median(map(abs,v)) for b,v in values.items()})

def comparisons(runs):
    rows=[]
    for c in CASES[:-1]:
        groups={m:[float(x['logZ']) for x in runs if x['case']==c and x['family']==m] for m in FAMILIES}
        best=max(median(g) for g in groups.values() if g)
        for m,g in groups.items():
            if not g:continue
            if len(g)!=3:raise ValueError((c,m,len(g)))
            z=median(g)
            rows.append(dict(case=c,family=m,description=FAMILIES[m],median_logZ=z,
                             min_logZ=min(g),max_logZ=max(g),delta_from_best=round(z-best,9)))
    return rows
