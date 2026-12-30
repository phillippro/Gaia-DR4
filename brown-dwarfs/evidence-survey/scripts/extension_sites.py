"""Indicative one-hour slots for seven more systems.
Sky geometry only. No inference about actual instrument performance,
fiber acquisition, weather, scheduling availability or sky background.
"""
import importlib.util
from pathlib import Path
import datetime,csv,warnings
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord,EarthLocation,get_sun,AltAz
from astropy.time import Time
from astropy.utils import iers
warnings.filterwarnings('ignore',message='.*dubious year.*')
D=Path(__file__).resolve().parents[1]
s=importlib.util.spec_from_file_location('local_geometry',D/'scripts'/'site.py')
tools=importlib.util.module_from_spec(s);s.loader.exec_module(tools)
sites={'Paranal':(-70.404,-24.627,2635.),'Maunakea':(-155.478,19.826,4160.)}
keys=['13724','19467','33632','174429','176535','112863','206505']
def run():
    coords={}
    for k in keys:
        fn=k if k!='174429' else 'pztel'
        q=tools.rows('provenance/gaia/'+fn+'_source.csv')[0]
        coords[k]=(float(q['ra0']),float(q['dec0']))
    # Find complete seasons using the intervening solar exclusion gaps.
    dates=[str(datetime.date(2026,10,1)+datetime.timedelta(days=i)) for i in range(1510)]
    table=tools.geometry(coords,{k:dates for k in keys})
    answer=[]
    for key in keys:
        site=min(sites,key=lambda k:abs(coords[key][1]-sites[k][1]))
        line=[a for a in table if a['hd']==key and a['site']==site and a['hours']>=1.8 and a['mid_utc']]
        date=np.array([datetime.date.fromisoformat(a['calendar']).toordinal() for a in line])
        idx=np.split(np.arange(len(line)),np.where(np.diff(date)>30)[0]+1)
        idx=[g for g in idx if len(g)>=90 and date[g[0]]>=datetime.date(2027,1,2).toordinal() and date[g[-1]]<datetime.date(2030,10,1).toordinal()]
        if len(idx)<3:
            idx=np.split(np.arange(len(line)),np.where(np.diff(date)>30)[0]+1)
            idx=[g[date[g]>=datetime.date(2027,1,2).toordinal()] for g in idx]
            idx=[g for g in idx if len(g)>=90]
        assert len(idx)>=3,(key,[(line[g[0]]['calendar'],len(g)) for g in idx])
        lng,lat,h=sites[site]
        obs=EarthLocation.from_geodetic(lng*u.deg,lat*u.deg,h*u.m)
        obj=SkyCoord(*coords[key],unit='deg')
        for name,m in [('w12_2',([.04,.11,.38,.49,.71,.96],[.06,.22,.27,.55,.78,.95])),
             ('w16_3',([.04,.11,.38,.49,.71,.96],[.06,.22,.46,.74,.83],[.10,.21,.55,.76,.95]))]:
            j=[];season=[]
            for i,t in enumerate(m):
                j.extend(idx[i][np.round((len(idx[i])-1)*np.array(t)).astype(int)])
                season.extend([i+1]*len(t))
            q=[line[l] for l in j]
            times=Time([r['mid_utc'] for r in q],format='isot',location=obs,scale='utc')
            bmjd=(times.tdb+times.light_travel_time(obj)).mjd
            T=times[None,:]+np.linspace(-.5,.5,7)[:,None]*u.hour
            frame=AltAz(obstime=T,location=obs,pressure=0.*u.hPa)
            sun=get_sun(T).transform_to(frame).alt.deg.max(0)
            el=obj.transform_to(frame).alt.deg.min(0)
            assert np.all((sun<=-18.)&(el>=35.)) and min(np.diff(bmjd))>1.
            for p,a in enumerate(q):
                answer.append(dict(hd=key,mode=name,index=p+1,season=season[p],calendar=a['calendar'],site=site,mid_utc=a['mid_utc'],
                   bmjd_tdb=bmjd[p],elevation_min=el[p],sun_max=sun[p],window_hours=a['hours'],meets=1))
            print(key,site,name,min(el),max(sun),q[0]['calendar'],q[-1]['calendar'],flush=True)
    assert len(answer)==196
    tools.save('inputs/extension_sites.csv',answer)
if __name__=='__main__':run()
