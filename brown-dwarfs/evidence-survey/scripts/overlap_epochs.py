"""Audit archival timing in the base 20 imaging fits and CD−35 2722.
Dates are as ingested. This does not manufacture new absolute positions.
The chord bound is a conservative ceiling at the stipulated stellar mass.
"""
from pathlib import Path
import csv,math,datetime as dt
import numpy as np
D=Path(__file__).resolve().parents[1]
def read(k):
    with (D/k).open() as f:return list(csv.DictReader(f))
def output(k,x):
    p=D/'results'/('image_epoch_'+k+'.csv')
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,list(x[0]));w.writeheader();w.writerows(x)
def ceiling(lag,ma,plx,m=13.,emax=.8):
    # Reflex semimajor axis in microarcseconds, P in days. Maximum
    # eccentric speed at periapsis. Ellipse diameter independently caps
    # each projected chord. Maximize the lower bound of the two ceilings.
    base=1000*plx*(m/1047.35)*ma**(-2./3.)*365.25**(-2./3.)
    motion=2.*math.pi*lag*math.sqrt((1.+emax)/(1.-emax))
    p=min(1000.,max(motion/2.,10.))
    def h(t):return min(2.,motion/t)*base*t**(2./3.)
    assert h(p)>=max(h(10.),h(1000.))-1.e-7
    return p,h(p)
def check():
    rows=[];status=[]
    def add(k,name,ma,plx,t,cam,complete,gaia,source):
        assert min(t)>40000 and min(gaia)>54000 and max(gaia)<60000
        assert len(t)==len(complete)==len(cam)
        z=[]
        for r,a,b in zip(t,cam,complete):
            i=int(np.argmin(abs(gaia-r)))
            d=float(gaia[i]-r)
            p,w=ceiling(abs(d),ma,plx)
            z.append(dict(id=k,system=name,path=source,reference_mass=ma,parallax=plx,
               instrument=a,complete=int(b),image_mjd=float(r),nearest_A_mjd=gaia[i],
               signed_days=d,gap=abs(d),period_at_bound=p,max_uas=w))
        rows.extend(z)
        j=min(z,key=lambda r:r['gap'])
        status.append(dict(id=k,system=name,nimage=len(z),ntwo=sum(r['complete'] for r in z),nA=len(gaia),
                min_days=j['gap'],camera=j['instrument'],max_uas=j['max_uas'],
                within_day=sum(r['gap']<=1 for r in z),within_week=sum(r['gap']<=7 for r in z),
                within_month=sum(r['gap']<=30 for r in z)))
    for row in read('results/all_targets.csv'):
        k=row['id']
        f='inputs/'+k+'.npz'
        if (D/f).is_file():
            with np.load(D/f,allow_pickle=False) as x:
                b=x['bb'].astype(bool)
                t=x['ti'][b];camera=x['cams'][b];both=x['keep'].reshape(-1,2).all(1)[b]
                g=x['tg'][:int(x['ng'])];mass=float(x['ma'])
        else:
            f='young/data/'+k+'.npz'
            with np.load(D/f,allow_pickle=False) as x:
                b=x['category']==0
                coords=x['t'][b].reshape(-1,2)
                assert np.all(coords[:,0]==coords[:,1])
                t=coords[:,0];camera=x['cam'][:len(t)];both=np.ones(len(t),bool)
                g=x['t'][x['category']==2];mass=float(x['ma'])
        assert len(g)==int(row['GaiaA']) and len(t)==int(row['nB']),(k,len(t),row['nB'])
        add(k,row['name'],mass,float(row['plx']),t,camera,both,g,f)
    assert len(status)==20
    cit=[r for r in read('results/cd_noise_parameters.csv') if
                (r['input'],r['mode'],r['model'],r['law'])==('rawsegSpline','grouped','0','annred')]
    c,=cit
    t=[(dt.date.fromisoformat(a)-dt.date(1858,11,17)).days+.5 for a in ['2009-01-06','2010-01-10','2018-01-30']]
    t.extend(float(x['jd'])-2400000.5 for x in read('spectral/visit_updates.csv') if x['version']=='raw')
    with np.load(D/'spectral/astro/cd_astrometry.npz') as x:g=x['jd'][x['body']==0]-2400000.5
    assert len(g)==84 and len(t)==5
    add('cd','CD−35 2722',float(c['mtot50'])-float(c['mb50'])/1047.35,float(c['plx50']),t,
        ['literature']*3+['GRAVITY']*2,[True]*5,g,'spectral/projection.py')
    output('match',rows);output('summary',status)
    print('Base',len(rows)-5,'closest',min(x['gap'] for x in rows[:-5]))
    print('Within 1d,7d,30d',*[sum(r[k] for r in status[:-1]) for k in ('within_day','within_week','within_month')])
    print('CD',status[-1])
if __name__=='__main__':check()
