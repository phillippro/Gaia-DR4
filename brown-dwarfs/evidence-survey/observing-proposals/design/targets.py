"""Planning star list. Offsets are projected east and north, in mas.
No absolute pointing or Phase 2 import is implied. Proper motion only.
"""
from common import *
import csv
import numpy as np
def degrees(hms):
    u,v,s=map(float,hms.split(':'))
    return math.copysign(abs(u)+v/60+s/3600,u)
def sexagesimal(x,ra=False):
    x=x/15. if ra else x
    dec=5 if ra else 4
    f=10**dec
    m,s=divmod(round(abs(x)*3600*f),60*f)
    h,m=divmod(m,60)
    return ('' if ra else('-'if x<0 else '+'))+f'{h:02d}:{m:02d}:{s/f:0{dec+3}.{dec}f}'
def star(tag):
    r=read(I/(tag+'_DR3.csv'))[0]
    if tag=='CD':
        ra,de=degrees(r['ra_hms'])*15.,degrees(r['dec_dms'])
    else:ra,de=map(float,(r['ra'],r['dec']))
    return (ra,de,float(r['ref_epoch']),float(r['pmra']),float(r['pmdec']),float(r['parallax']))
def move(tag,epoch,offset=(0.,0.)):
    ra,de,t,pa,pd,plx=star(tag)
    east=pa*(epoch-t)+offset[0]
    north=pd*(epoch-t)+offset[1]
    return ra+east/(3600000*math.cos(math.radians(de))),de+north/3600000
def coord(tag,t,offset=(0.,0.)):
    a,d=move(tag,t,offset)
    return sexagesimal(a,True),sexagesimal(d)
def target(name,ra,de,t,mag,pa,pd,plx,note):
    return dict(Name=name,RA=ra,Dec=de,System='ICRS',Mag=mag,pmra_arcsec=fmt(pa/1000,7),pmde_arcsec=fmt(pd/1000,7),
                Epoch=fmt(t,3),Plx=fmt(plx,4),Note=note)
def make():
    # Verify the DR3 reference solution against the SIMBAD J2000 positions.
    ra,de=move('HD',2000.)
    assert max(abs(ra-degrees('21:45:21.9052532928')*15.),abs(de-degrees('-12:47:00.060804636')))*3600000<.02
    hd=star('HD');cd=star('CD')
    rows=[target('HD 206893',*coord('HD',2016.),2016.,'V=6.69,G=6.59,K=5.593',*hd[3:],
               'A is the FT and AO reference. Use separate SC fibre offsets for B and c.')]
    save(D/'forms/HD_target.csv',rows)
    rows=[]
    for tag,name in [('HD','HD 206893 A'),('CD','CD-35 2722 A')]:
        for yr in (2000.,2016.,2017.5,2027.5,2028.15,2028.6,2029.6):
            ra,de=coord(tag,yr)
            rows.append(dict(name=name,ref_epoch=yr,ra=ra,dec=de))
    save(O/'primary_positions.csv',rows)
    al=[v for v in read(O/'cd_visits.csv')if v['plan']=='late']
    def epoch(r):return 2000.+(float(r['bjd_tdb'])-2451545.)/365.25
    def row(r):
        t=epoch(r)
        g=coord('CD',t);s=coord('CD',t,(float(r['east_mas']),float(r['north_mas'])))
        return dict(visit=r['visit'],mid_utc=r['mid_utc'],year=fmt(t,5),guide_RA=g[0],guide_Dec=g[1],science_RA=s[0],science_Dec=s[1],
                     east_mas=r['east_mas'],north_mas=r['north_mas'],slit_PA=r['slit_PA_deg'])
    save(O/'cd_pointing.csv',map(row,al))
    y=read(I/'cdsky.csv')
    f=(date.fromisoformat(y[1]['date'])-date.fromisoformat(y[0]['date'])).days
    speed=[365.25*(float(y[1][k])-float(y[0][k]))/f for k in ['E50','N50']]
    y0=2000.+((date.fromisoformat(y[0]['date'])-date(2000,1,1)).days-.5)/365.25
    d0=[float(y[0][k])+v*(2028.15-y0)for k,v in zip(['E50','N50'],speed)]
    pv=[v+u for u,v in zip(speed,cd[3:5])]
    sc=target('CD-35 2722 B',*coord('CD',2028.15,d0),2028.15,'H=12.78,K=12.01',pv[0],pv[1],cd[5],
        'B is the science object and slit viewer reference. Predicted position. Refresh before Phase 2.')
    gs=target('CD-35 2722 A',*coord('CD',2000.),2000.,'R=10.68,H=7.28,K=7.05',*cd[3:],
        'AO reference only. Propagate to visit date for the separate NGS fields.')
    save(D/'forms/CD_targets.csv',[sc,gs])
    print(sc,gs)
if __name__=='__main__':make()
