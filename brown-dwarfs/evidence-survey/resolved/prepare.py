"""Recover SCR J1845−6357 astrometry without reusing catalogue parameters.

Capture only from the two earlier packages. A single transit contributes
one coordinate per component. The capture and the science fit are separate
so that no upstream output is modified, or needed for a replay.
"""
from pathlib import Path
import csv,hashlib,sys,datetime
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
P=Path(__file__).resolve().parent
D=P/'data'
A,B='6439125097427143808','6439125097428575360'
T=7.5*365.25
JD=2455197.5+T
MAS=180*3600*1000/np.pi
def read(f):return list(csv.DictReader(open(f)))
def save(f,r):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def capture():
    a=[]
    for suffix in ['moons/observed/epoch_scrpair.csv','companion-data/input/scr_visits.csv',
                   'companion-data/input/scr_relative.csv','companion-data/results/scr_epochs.csv',
                   'companion-data/results/primary_rvs.csv','companion-data/results/gaia_transits.csv',
                   'companion-data/results/scr_influence.csv','companion-data/results/scr_binary.csv','companion-data/results/scr_ecc_shapes.csv']:
        src=P.parents[1]/suffix;dst=D/src.name
        if src.name in ['primary_rvs.csv','gaia_transits.csv']:
            save(dst,[x for x in read(src) if x['source_id']==A])
        else:dst.write_bytes(src.read_bytes())
        a.append(dict(origin=suffix,sha256=digest(src),copy=dst.name,subset=src.name!=dst.name or digest(src)!=digest(dst),snapshot=digest(dst)))
    save(D/'origin.csv',a)
def frame(r,d):
    r,d=np.deg2rad([float(r),float(d)])
    return np.array([[-np.sin(r),np.cos(r),0.],
        [-np.sin(d)*np.cos(r),-np.sin(d)*np.sin(r),np.cos(d)],
        [np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]])
def scans():
    frozen={(r['source_id'],r['transit_id']):r for r in read(D/'scr_visits.csv')}
    used=[];out=[];pos={}
    for r in read(D/'epoch_scrpair.csv'):
        sid=r['source_id'];tid=r['transit_id']
        p=frame(r['ra0'],r['dec0']);np.testing.assert_array_equal(pos.setdefault(sid,p),p)
        def series(col):
            v=r[col];assert v[0]=='(' and v[-1]==')'
            u=[x.strip() for x in v[1:-1].split(',')];assert len(u)==10
            return u[1:]
        if r['blended']!='false':continue
        ok=np.array([x=='true' for x in series('used_by_agis_al')])
        if sum(ok)<4:continue
        t,pa,y,s,c=np.array([series(k) for k in ('obs_time_tcb','scan_pos_angle','centroid_pos_al','centroid_pos_error_al','colour_factor_al')],float)
        ok&=np.isfinite(t+pa+y+s+c)&(s>0)&(t>0)
        if sum(ok)<4:continue
        keep=ok&(abs(y-np.median(y[ok]))<=5*np.hypot(s,np.median(s[ok])))
        n=sum(keep)
        if n<4:continue
        w=s[keep]**-2;formal=1/np.sqrt(w.sum());w/=w.sum()
        day=(w@t[keep]+float(r['obs_time_bary_corr']))/8.64e13
        al=w@y[keep];theta=np.deg2rad(pa[keep])
        chi=np.sum(((y[keep]-al)/s[keep])**2)/(n-1)
        x=dict(day=day,y=al,u=w@np.sin(theta),v=w@np.cos(theta),pf=float(r['parallax_factor_al']),colour=w@c[keep],formal=formal)
        q=frozen.pop((sid,tid))
        assert bool(q['multi']=='True')==bool(r['multipeak']=='true') and int(q['n'])==n
        np.testing.assert_allclose(list(x.values()),[float(q[k]) for k in x],atol=1.e-9,rtol=1.e-11)
        used.append(dict(**x,sid=sid,tid=tid,n=n,multi=r['multipeak']=='true',red=chi))
    assert not frozen
    goodA={r['day'] for r in used if r['sid']==A and not r['multi']}
    saved={r['transit_id']:r for r in read(D/'scr_influence.csv')}
    for x in sorted(used,key=lambda u:u['day']):
        u,v=np.array([x['u'],x['v']]),x['sid']
        ax=u@pos[v][:2]@pos[A].T
        pair=bool(min(abs(x['day']-t) for t in goodA)*86400.<30.) if v==B else False
        if v==B and not x['multi']:
            z=saved[x['tid']]
            assert (z['matched']=='True')==pair
            np.testing.assert_allclose(float(z['red_chi']),x['red'],atol=1.e-6)
        # Apply the full tangent-plane rotation also to the mean coordinate.
        out.append(dict(**x,days=x['day']-T,east=ax[0],north=ax[1],value=x['y']-MAS*ax[2],paired=pair))
    assert len(out)==138
    save(D/'scans.csv',out)
def images():
    out=[]
    for r in read(D/'scr_relative.csv'):
        # Published dates have no clock. Match the stated UT-noon convention.
        t=(datetime.date.fromisoformat(r['date'])-datetime.date(2010,1,1)).days+.5-T
        rho=float(r['sep_mas'])
        out.append(dict(date=r['date'],mode='printed',days=t,rho=rho,pa=float(r['pa_deg']),sr=np.hypot(2.,float(r['sigma_sep'])),
              st=np.hypot(2.,rho*np.deg2rad(float(r['sigma_pa']))),rs=0.,rt=0.))
    a=[r for r in read(D/'scr_epochs.csv') if r['adopt']=='True']
    t=Time([float(r['mjd']) for r in a],format='mjd',scale='utc')
    axis=frame(281.30049,-63.96032)[2]
    d=t.tcb.jd-JD+axis@get_body_barycentric('earth',t).xyz.to_value('au')*(499.00478/86400.)
    for r,jd in zip(a,d):
        rho=float(r['sep']);pa=float(r['pa'])
        out.append(dict(date=r['date'],mode='ERIS' if r['instrument']=='ERIS' else 'NACO',days=jd,
            rho=rho,pa=pa,sr=float(r['independent_radial_mas']),st=float(r['independent_transverse_mas']),
            rs=rho*float(r['global_scale']),rt=rho*np.deg2rad(float(r['global_north_deg']))))
    assert len(out)==len(set(r['date'] for r in out))==15
    save(D/'images.csv',out)
def velocities():
    r=[]
    for a in read(D/'primary_rvs.csv'):
        assert a['single_source']=='True' and a['suspect']=='False'
        d=Time(float(a['bjd']),format='jd',scale='tdb').tcb.jd-JD
        r.append(dict(id=a['night'],inst='CRIRES',days=d,rv=float(a['rv_ms'])/1000.,sigma=float(a['work_ms'])/1000.))
    assert len(r)==4
    for a in read(D/'gaia_transits.csv'):
        assert a['status']=='low signal, combined RV' and a['rv_validity_flag']=='true'
        r.append(dict(id=a['transit_id'],inst='RVS',days=float(a['bjd_tcb'])-JD,rv=float(a['rv_kms']),sigma=float(a['sigma_kms'])))
    assert len(r)==52
    save(D/'velocity.csv',r)
if __name__=='__main__':
    if sys.argv[1:]==['--capture']:capture()
    for z in read(D/'origin.csv'):assert z['snapshot']==digest(D/z['copy'])
    scans();images();velocities()
