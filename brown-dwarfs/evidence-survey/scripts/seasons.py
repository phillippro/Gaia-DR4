"""Illustrative 2027–2029 UT calendar. Include only geometry, no observing commitments."""
import csv,datetime
import numpy as np
from pathlib import Path
from astropy.coordinates import get_sun
from astropy.time import Time
D=Path(__file__).resolve().parents[1]
coords={'206893':(326.34174116725364,-12.783352411263932),'4747':(12.3642473359,-23.211860713),
        '190406':(301.023949348,17.0681492077),'984':(3.54323354217,-7.19944515678),
        '182488':(290.892197755,33.2227448087),'72946':(128.962942958,6.62209897667)}
days=[datetime.datetime(2027,1,1,12)+datetime.timedelta(days=i) for i in range(1096)]
t=Time(days,scale='tt');sky=get_sun(t);years=np.array([x.year for x in days])
rows=[]
for k,(ra,dec) in coords.items():
    a,d=np.deg2rad([ra,dec])
    elong=np.rad2deg(np.arccos(np.sin(d)*np.sin(sky.dec.radian)+np.cos(d)*np.cos(sky.dec.radian)*np.cos(a-sky.ra.radian)))
    centers=[np.argmax(np.where(years==y,elong,-1.)) for y in (2027,2028,2029)]
    if centers[0]<54:centers=centers[1:]
    for mode,vis in [('one',centers[0]+np.array([-54,-32,-2,16,39,64])),
        ('two',np.r_[centers[0]+np.array([-49,-7,30]),centers[1]+np.array([-32,-10,50])])]:
        for j,i in enumerate(vis):
            rows.append(dict(hd=k,mode=mode,index=j+1,mjd=t[i].mjd,calendar=days[i].date().isoformat(),
                elong_deg=round(elong[i],1),ra_deg=ra,dec_deg=dec))
with open(D/'inputs'/'visits.csv','w') as f:
    w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)

# Longer visibility windows for the independent cadence experiment.
pool=[]
for k,(ra,dec) in coords.items():
    a,d=np.deg2rad([ra,dec])
    elong=np.rad2deg(np.arccos(np.sin(d)*np.sin(sky.dec.radian)+np.cos(d)*np.cos(sky.dec.radian)*np.cos(a-sky.ra.radian)))
    centers=[np.argmax(np.where(years==y,elong,-1.)) for y in (2027,2028,2029)]
    for j,i in enumerate(centers):
        for it in range(max(0,i-76),min(len(days),i+77)):
            if elong[it]>=100.:
                pool.append(dict(hd=k,season=j+1,mjd=t[it].mjd,calendar=days[it].date().isoformat(),elong_deg=round(elong[it],2)))
with open(D/'inputs'/'pool.csv','w') as f:
    w=csv.DictWriter(f,pool[0].keys());w.writeheader();w.writerows(pool)

