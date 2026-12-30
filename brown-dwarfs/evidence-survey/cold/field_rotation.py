"""Independent optical plates and flux for J1351, J2325 and J1316.

Retain the original definitions of the DR4 reference frame. Use
Gaia A only to set the tangent origin and use no image of A or B
in the plate calibration. E/W directions are in the A tangent plane.
"""
import field,plates
from field import *
import subprocess
from collections import defaultdict,Counter
KEYS=('w23','w30','w33')
P2=P/'field'/'clocks'
def origins():
    f=P2/'centres.csv'
    if f.exists():
        return {r['id']:frame(float(r['ra0']),float(r['dec0'])) for r in rd(f)}
    needed={r[q+'_id'] for r in rd(P/'targets.csv') if r['key']in KEYS for q in 'ab'}
    A={}
    for r in rd(P/'cache.csv'):
        ids=set(r['sources'].split())&needed
        if not ids:continue
        with open(S.parent/'moons'/'observed'/r['name'])as fd:
            cols=fd.readline().split(',')[:5]
            assert cols[1:]==['source_id','transit_id','ra0','dec0']
            for line in fd:
                _,sid,_,a,d,_=line.split(',',5)
                if sid not in ids:continue
                if sid in A:assert A[sid]==(a,d)
                A[sid]=a,d
    assert needed==set(A)
    save(f,[dict(id=sid,ra0=a,dec0=d)for sid,(a,d)in sorted(A.items())])
    return origins()
def download():
    rows=[]
    for r in rd(F/'urls_clock.csv'):
        k=r['key'];t=r['table']
        p=F/(k+'_'+t+'.csv')
        if not p.exists():
            subprocess.run(['curl','-fL','--max-time','160','--retry','2','-sS',r['query'],'-o',str(p)],check=True)
        n=len(rd(p));assert 0<n<50000
        rows.append(dict(**r,file=p.name,bytes=p.stat().st_size,n=n,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    assert len(rows)==9
    save(P2/'files.csv',rows)
def expand():
    orig=origins()
    links=rd(F/'urls_deep.csv');meta=[];refs=[];raw=[]
    for r in links:
        k=r['key'];t=r['table']
        p=F/'deep'/(k+'_'+t+'.csv')
        if not p.exists():
            subprocess.run(['curl','-fL','--max-time','180','--retry','1','-sS',r['query'],'-o',str(p)],check=True)
        n=sum(1 for line in p.open())-1
        assert 0<n<50000,n
        meta.append(dict(**r,file=p.name,bytes=p.stat().st_size,n=n,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    for k in KEYS:
        if k=='w30':continue
        a,b=field.work(k,orig,F/'deep')
        refs+=a;raw+=b
    base=rd(P2/'raw.csv')
    assert {u['det']for u in raw}=={r['det']for r in base if r['key']!='w30'}
    (P2/'deep').mkdir(exist_ok=True)
    for k,q in [('raw',raw),('references',refs),('files',meta)]:save(P2/'deep'/(k+'.csv'),q)
def main(command='main'):
    P2.mkdir(exist_ok=True)
    if command=='extra':return expand()
    if command=='calibrate':return plates.main(P2/'deep',True)
    refs=[];raw=[];cal=[]
    if command=='main':
        download();orig=origins()
        for k in KEYS:
            a,b=field.work(k,orig)
            refs+=a;raw+=b
        save(P2/'raw.csv',raw);save(P2/'references.csv',refs)
        plates.main(P2,True)
    else:raise ValueError(command)
    x=rd(P2/'corrected.csv')
    y={r['det']for r in x}
    for k in KEYS:
        h=[r for r in raw if r['key']==k]
        a=[r for r in refs if r['key']==k]
        r=[q for q in h if q['det']in y]
        assert len(r)==len({q['mjd']for q in r})and set(q['id']for q in h).isdisjoint(q['id']for q in a)
        w=dict(key=k,total=len(h),good=sum(q['good']for q in h),plates=len(r),stars=len({q['id']for q in a}),
             refs=len(a),nights=len(set(int(q['mjd'])for q in r)),span=np.ptp([q['mjd']for q in r])/365.25 if r else '',
             omitted=sum(q['good']for q in h)-len(r),first=min([q['mjd']for q in r],default=''),last=max([q['mjd']for q in r],default=''))
        print(w)
        cal.append(w)
    save(P2/'coverage.csv',cal)
if __name__=='__main__': main(*sys.argv[1:])
