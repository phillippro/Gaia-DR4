"""Audit the UTC convention of the public binary RV and phase epochs.

Never change an input data file. Use topocentric MJD(UTC) as a control
and barycentric mid-exposures (TDB) as an alternative for the short orbit.
The reference epoch remains a fixed numerical MJD. Phase absorbs any constant.
The Kepler period is an arrival-time period, without a systemic redshift correction.
"""
from phase_data import D,write
import numpy as np,csv
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy import units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
paranal=EarthLocation.from_geodetic(-70.4045*u.deg,-24.6274*u.deg,2635.*u.m)
coord=SkyCoord(92.6434*u.deg,-21.8693*u.deg)
def bjd(t):
    x=Time(t,scale='utc',format='mjd',location=paranal)
    return np.asarray((x.tdb+x.light_travel_time(coord,kind='barycentric',ephemeris='builtin')).mjd)
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def times():
    raw=read(D.parent/'gravity'/'gl229_raw.csv')
    allr=[r for r in raw if r['target']=='HD 42581 B' and r['instrument']=='CRIRES']
    cl=read(D/'rv_precision.csv')
    idx=read(D/'index.csv')
    out=[];allvis=[];g=[]
    for i,row in enumerate(cl):
        rv=float(row['mjd'])
        files=[x for x in allr if abs(float(x['mjd_obs'])-rv)<.12]
        seen=[v.removesuffix('.fits') for q in idx if int(q['epoch'])==i and q['role']=='B' for v in q['input'].split()]
        assert set(seen)==set(r['dp_id'] for r in files),(i,seen)
        start=np.array([float(r['mjd_obs']) for r in files])
        t=np.array([float(r['exposure']) for r in files])
        assert np.ptp(t)==0. and abs(start.mean()-rv)<1.e-8
        mid=start+.5*t/86400.
        avg=float(np.average(mid,weights=t))
        g.extend(mid)
        for r,tm in zip(files,mid):
            allvis.append(dict(i=i,dp_id=r['dp_id'],start=r['mjd_obs'],seconds=r['exposure'],mid=tm))
        out.append(dict(epoch=i,mjd_printed=rv,raw_n=len(t),seconds=t[0],UTC_mean_mid=avg,
                     span_min=1440.*np.ptp(mid)+t[0]/60.,start_error_s=(rv-start.mean())*86400.,mid_shift_s=(avg-rv)*86400.))
    bj=bjd(g)
    for t,x in zip(bj,allvis):x['BJDmid_minus2400000p5']=t
    for i,r in enumerate(out):
        t=np.mean([a['BJDmid_minus2400000p5'] for a in allvis if a['i']==i])
        r.update(bary=t,bary_minus_mid_s=(t-r['UTC_mean_mid'])*86400.,full_s=(t-r['mjd_printed'])*86400.)
    write('clock_rv',out);write('clock_exposures',allvis)
    print('RV starts',[(r['raw_n'],r['seconds'],round(r['full_s'],1)) for r in out])
    return out
def corrected(d):
    return np.asarray(bjd(d['tm']))
if __name__=='__main__':
    times()
    with np.load(D/'closures.npz',allow_pickle=False) as f:t=f['tm'].copy();b=corrected(f)
    write('clock_cp',[dict(i=i,mid=x,bary=y,correction_s=(y-x)*86400.) for i,(x,y) in enumerate(zip(t,b))])
