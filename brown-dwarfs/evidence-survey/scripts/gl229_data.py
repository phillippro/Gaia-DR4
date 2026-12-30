"""Check and join the published CRIRES+ numbers and the more precise times.
This is one set of seven epochs. Do not treat the two publications as two
data sets or use the fitted Ba–Bb astrometric predictions as observations.
"""
from datetime import datetime,timezone
from pathlib import Path
import fitz,re,sys,csv,hashlib
D=Path(__file__).resolve().parents[1]
def read(p):
    with fitz.open(p) as f:
        return [[u.strip() for u in a.get_text().splitlines() if u.strip()] for a in f]
def join(root):
    records=[]
    for code,pages in [('2410.11953','33'),('2502.05359','4,14')]:
        p=root/('gl'+code+'.pdf')
        records.append(dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),pages=pages,
               reference='https://arxiv.org/pdf/'+code))
    pdf=read(root/records[0]['file'])
    obs=pdf[32];assert 'Extended Data Table 3' in ' '.join(obs)
    idx=next(i for i,q in enumerate(obs) if q.startswith('60359'))
    u=read(root/records[1]['file']);clock=u[3]
    start=next(i for i,q in enumerate(clock) if q.startswith('2024-02-19'))
    out=[]
    for i in range(7):
        date,b,c=obs[idx+3*i:idx+3*i+3]
        ba,ea=map(float,b.split('±'));bb,eb=map(float,c.split('±'))
        h=clock[start+5*i:start+5*i+5]
        assert [ba,bb,ea,eb]==list(map(float,h[1:]))
        dt=datetime.fromisoformat(h[0]).replace(tzinfo=timezone.utc)
        mjd=dt.timestamp()/86400.+40587.
        assert abs(mjd-float(date))<.006
        out.append(dict(UTC=dt.isoformat(),mjd=mjd,published_mjd=date,Ba=ba*1000.,Bb=bb*1000.,eBa=ea*1000.,eBb=eb*1000.))
    assert '12.1346' in ' '.join(u[13])
    for name,rows in [('gl229_double',out),('gl229_sources',records)]:
        with open(D/'inputs'/(name+'.csv'),'w') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':join(Path(sys.argv[1]))
