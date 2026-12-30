"""Recheck approximate calendar slots, then pass exact UTC and barycentric times
to the blind screen. The photometric Moon background and actual instrument
availability are not part of the geometry.
"""
from observing import *
from collections import defaultdict
def campaigns():
    plans=rows('inputs/planned.csv')
    site={(r['hd'],r['site'],r['calendar']):r for r in rows('inputs/site.csv')}
    coords={r['hd']:(float(r['ra_deg']),float(r['dec_deg'])) for r in rows('inputs/visits.csv')}
    fixed=rows('inputs/scheduled.csv');out=[]
    for k in coords:
        obs='Maunakea' if k in ('182488','190406') else 'Paranal'
        lat,lon,h=(-24.627,-70.404,2635.) if obs=='Paranal' else (19.826,-155.478,4160.)
        loc=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,h*u.m)
        obj=SkyCoord(*coords[k],unit='deg')
        targets=[(r['case'],r['calendar'],r['season']) for r in fixed if r['hd']==k]
        targets +=[(r['mode'],r['calendar'],r['season']) for r in plans if r['hd']==k and r['mode'] in ['w12_2','w16_3','w12_3']]
        count=defaultdict(int)
        sr=[site[k,obs,v[1]] for v in targets]
        t=Time([r['mid_utc'] for r in sr],format='isot',scale='utc',location=loc)
        bjd=(t.tdb+t.light_travel_time(obj)).mjd
        el=[];sun=[]
        for delta in [-.5,0.,.5]:
            z=t+delta*u.hour
            hor=AltAz(obstime=z,location=loc)
            el.append(obj.transform_to(hor).alt.deg);sun.append(get_sun(z).transform_to(hor).alt.deg)
        for i,((name,key,season),r) in enumerate(zip(targets,sr)):
            count[name]+=1
            a=min(e[i] for e in el);s=max(e[i] for e in sun)
            out.append(dict(hd=k,mode=name,index=count[name],season=season,calendar=key,site=obs,
                mid_utc=r['mid_utc'],bmjd_tdb=bjd[i],elevation_min=a,sun_max=s,window_hours=r['hours'],
                meets=int(a>35 and s<-18)))
    save('inputs/campaigns.csv',out)
    missed=[r for r in out if not r['meets']]
    print('test',len(out),'missed',len(missed),missed[:4])
if __name__=='__main__':campaigns()

