"""Cross-match the HD 4747 velocities with auxiliary measurements. No duplicate RVs.
The two Keck files describe identical exposures. The CORALIE channels are
taken from the same ESO CCF products as the velocities. Photometry is binned
for a diagnostic only. No flux measurement is added to the orbit likelihood.
"""
from pathlib import Path
import csv,hashlib,os,statistics as st,math
from collections import defaultdict
D=Path(__file__).resolve().parents[1];dest=D/'inputs'
source=Path(os.environ.get('BD_4747_DATA',D.parents[3]/'dwarfs/data/combined/HD4747'))
def save(path,rows):
    with open(dest/(path+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def med(vals):
    vals=[v for v in vals if math.isfinite(v)]
    return st.median(vals) if vals else ''
def read():
    files=[source/('HD4747_'+s) for s in ['KECK.vels','activity_HIRES_Teklu2025.tsv','photo_TESS.txt']]
    files.extend([D.parent/'multi-host/input/source/4747_coralie.csv',D.parent/'multi-host/input/final/4747_rv.csv'])
    provenance=[dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files]
    a=[list(map(float,s.split())) for s in files[0].read_text().splitlines()[1:] if s.strip()]
    b=list(csv.DictReader(open(files[1]),delimiter='\t'))
    c=list(csv.DictReader(open(files[3])))
    matched=[];used=set()
    for r in csv.DictReader(open(files[4])):
        t=float(r['mjd']);key=r['inst']
        if key=='Gaia':continue
        keck=key.startswith('KECK')
        pool=a if keck else c
        ts=lambda q:(q[0] if keck else float(q['bjd']))-2400000.5
        take=sorted(pool,key=lambda q:abs(t-ts(q)))[:int(r['n_exp'])]
        dist=max(abs(ts(q)-t) for q in take)
        assert dist<.35,(key,t,dist)
        err=lambda q:q[2] if keck else float(q['error'])
        rv=lambda q:q[1] if keck else float(q['rv'])
        vals=sum(rv(q)/err(q)**2 for q in take)/sum(1./err(q)**2 for q in take)
        assert max(abs(vals-float(r['velocity'])),0.)<1.e-6
        for q in take:
            x=(key,ts(q));assert x not in used;used.add(x)
        row=dict(inst=key,t=t,n=len(take),max_dt=dist,rv_check=vals-float(r['velocity']))
        if keck:
            peers=[min(b,key=lambda s:abs(float(s['BJD'])-q[0])) for q in take]
            assert max(abs(float(p['BJD'])-q[0]) for p,q in zip(peers,take))<.0001
            row.update(S=med([q[3] for q in take if q[3]>0.]),Halpha=med([q[4] for q in take if q[4]>0.]))
            for name,title in [('RHKp','RHKp'),('NZP_correction_m_s','NZP')]:
                row[title]=med([float(p[name]) for p in peers if p[name] not in ('NA','')])
        else:
            for name,title in [('bis_kms','BIS'),('fwhm_kms','FWHM'),('contrast','contrast')]:
                row[title]=med([float(q[name]) for q in take if q[name] not in ('NA','')])
        matched.append(row)
    print(len(used),len(matched),max(abs(r['rv_check']) for r in matched),max(r['max_dt'] for r in matched))
    groups=defaultdict(list)
    for line in files[2].read_text().splitlines()[1:]:
        if not line.strip():continue
        t,f,e=map(float,line.split()[:3])
        if all(map(math.isfinite,(t,f,e))) and f>0 and e>0:groups[math.floor(t*10.)].append([t,f,e])
    phot=[];prev=-1.e8;chunk=0
    for group in sorted(groups):
        u=groups[group];t=med([v[0] for v in u])
        if t-prev>4.:chunk+=1
        f=med([v[1] for v in u])
        if len(u)>=3:
            phot.append(dict(block=chunk,tbjd=t,mjd=t+56999.5,pdcsap=f,noise=1.4826*med([abs(v[1]-f) for v in u])/math.sqrt(len(u)),n=len(u)))
        prev=t
    print(len(phot),chunk)
    save('activity4747',matched);save('TESS4747',phot);save('indicators4747',provenance)
if __name__=='__main__':read()
