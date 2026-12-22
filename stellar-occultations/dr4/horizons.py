#!/usr/bin/env python3
"""Query external orbits for shortlisted Gaia DR4 asteroid transits.

python horizons.py targets.csv external.csv [--cache jpl_cache]
Input CSV: number_mp, epoch (or t0) in TCB days since JD 2455197.5.
Optional: ra,dec (SSO, deg), x_gaia,y_gaia,z_gaia (or x,y,z; au),
star_ra,star_dec (deg, astrometric, propagated to Gaia at epoch,
before solar bending), or old survey.py rank.csv (rs,ds,ref_epoch,
pmra,pmdec,parallax). Optional star_sigma_mas is an isotropic error.
All IDs are preserved as text. One output row per input, including failures.
The external JPL solution can share MPC/Gaia data and is not a guarantee of
leave-transit-out independence. No geocentric fallback for the target.
Dependencies: requests, numpy, scipy, astropy (includes pyerfa).
"""
import argparse
import csv
import hashlib
import json
import math
import re
import time
from pathlib import Path

import erfa
import numpy as np
import requests
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.special import ndtr

URL = 'https://ssd.jpl.nasa.gov/api/horizons.api'
SBDB = 'https://ssd-api.jpl.nasa.gov/sbdb.api'
J0, AU = 2455197.5, 149597870.7
MAS = 180 * 3600000 / math.pi
DT = 15.0


def get_json(url, params, cache):
    """Use a local immutable raw-response cache and serial requests."""
    key = hashlib.sha256(json.dumps([url,params], sort_keys=True).encode()).hexdigest()
    file = cache / (key + '.json')
    if file.exists():
        return json.loads(file.read_text())['payload']
    for i in range(3):
        try:
            time.sleep(0.5 * 4**i)
            r = requests.get(url, params=params, timeout=(10, 60))
            r.raise_for_status()
            payload = r.json()
            if payload.get('error'):
                raise ValueError(payload['error'])
            tmp = file.with_suffix('.tmp')
            tmp.write_text(json.dumps(dict(query=r.url, payload=payload)))
            tmp.replace(file)
            return payload
        except requests.RequestException:
            if i == 2:
                raise


def external(number, t, cache):
    """Get three astrometric positions. Q3 would be apparent, not ICRF."""
    tt = np.ravel(t.tt.jd)[:,None] + np.array([-DT, 0., DT])/86400
    tt, mapping = np.unique(tt.ravel(), return_inverse=True)
    params = dict(format='json', COMMAND=f"'{number};'", CENTER="'500@-139479'",
                  EPHEM_TYPE="'OBSERVER'", TIME_TYPE="'TT'", CAL_FORMAT="'JD'",
                  TLIST="'" + ','.join(f'{j:.10f}' for j in tt) + "'",
                  QUANTITIES="'1,20,37'", ANG_FORMAT="'DEG'", EXTRA_PREC="'YES'",
                  CSV_FORMAT="'YES'", TIME_DIGITS="'FRACSEC'")
    result = get_json(URL,params,cache)['result']
    target = re.search(r'Target body name:\s*(\d+) (.*?)\s*\{source: ([^}]+)\}', result)
    if not target or int(target[1]) != number or 'Gaia (spacecraft) (-139479)' not in result:
        raise ValueError('Incorrect target or observer')
    header, values = result.split('$$SOE')
    names = [s.strip() for s in header.splitlines()[-2].split(',')]
    if 'JDTT' not in names[0] or names[3:10] != [
            'R.A.___(ICRF)','DEC____(ICRF)','delta','deldot','SMAA_3sig','SMIA_3sig','Theta']:
        raise ValueError('Unexpected Horizons columns')
    lines = values.split('$$EOE')[0].strip().splitlines()
    data = np.array([[float(v) if v.strip() not in ('n.a.','') else np.nan
                      for v in [row[0], *row[3:10]]] for row in csv.reader(lines)])
    if data.shape != (len(tt),8) or not np.isfinite(data[:,:5]).all() or max(abs(data[:,0]-tt))>3e-9:
        raise ValueError('Incomplete or mistimed positions')
    return [(target[3], block) for block in data[mapping].reshape(-1,3,8)]


def diameter(number, cache):
    sb = get_json(SBDB, {'des':str(number),'phys-par':'1'},cache)
    if sb['object']['des']!=str(number) or not sb['object']['kind'].startswith('a'):
        raise ValueError('SBDB identity mismatch')
    d = next((p for p in sb.get('phys_par',[]) if p['name']=='diameter' and p['units']=='km'),{})
    return dict(sbdb_orbit=sb['object']['orbit_id'], solution_date=sb['orbit']['soln_date'],
                diameter_km=float(d.get('value') or 'nan'), diameter_err_km=d.get('sigma'),
                diameter_ref=d.get('ref'))


def unit(x):
    return x/np.linalg.norm(x)


def vec(ra,dec):
    return erfa.s2c(*np.deg2rad([ra,dec]))


def angles(p):
    a,b = np.rad2deg(erfa.c2s(p))
    return a%360,b


def basis(p):
    a,_ = erfa.c2s(p)
    east = np.array([-np.sin(a),np.cos(a),0.])
    return np.array([east,np.cross(p,east)])


def offset(p,ref):
    return (basis(ref)@p)*MAS/np.dot(p,ref)


def bent(p, sun_to_gaia, distance=None):
    q = p if distance is None else unit(sun_to_gaia+distance*p)
    return unit(erfa.ld(1., p, q, unit(sun_to_gaia), np.linalg.norm(sun_to_gaia), 1e-6))


def have(row, keys):
    return all(row.get(k) and np.isfinite(float(row[k])) for k in keys)


def propagate(row, t, xyz):
    if have(row,['star_ra','star_dec']):
        return vec(float(row['star_ra']),float(row['star_dec']))
    if not have(row,['rs','ds','ref_epoch','pmra','pmdec','parallax']):
        return None
    s = vec(float(row['rs']),float(row['ds']))
    dt = t.tcb.jyear-float(row['ref_epoch'])
    pm = np.array([float(row['pmra']),float(row['pmdec'])])
    return unit(s + (basis(s).T@pm*dt - xyz*float(row['parallax']))/MAS)


def inputs(row):
    number = int(row['number_mp'])
    day = float(row.get('epoch') or row['t0'])
    if row.get('type') and int(row['type'])!=3:
        raise ValueError('SSO must be an asteroid (type=3)')
    if number <= 0 or not np.isfinite(day):
        raise ValueError('Invalid number_mp or epoch')
    t = Time(J0,day,format='jd',scale='tcb')
    return number, t


def solve(row, cache, ephemeris=None):
    number,t = inputs(row)
    solution,data = ephemeris if ephemeris is not None else external(number,t,cache)[0]
    jdtt, ra, dec, dist, radial, major, minor, theta = data[1]
    positions = np.array([vec(*a[1:3]) for a in data])
    velocity = (positions[2]-positions[0])/(2*DT)
    vx,vy = (basis(positions[1])@velocity)*MAS
    speed = np.hypot(vx,vy)
    r = dict(jpl_status='ok', jpl_solution=solution, jd_tt=jdtt,
             jpl_ra_icrf=ra, jpl_dec_icrf=dec, range_au=dist, radial_kms=radial,
             jpl_vx_mas_s=vx, jpl_vy_mas_s=vy, vsky_kms=speed/MAS*dist*AU,
             axis_a_3sigma_mas=1000*major, axis_b_3sigma_mas=1000*minor,
             theta_east_to_north_deg=theta)
    try:
        r.update(diameter(number,cache))
        r['radius_mas_ext']=r['diameter_km']*MAS/(2*dist*AU)
    except Exception as e:
        r.update(sbdb_error=str(e)[:200],radius_mas_ext=float('nan'))
    keys = ['x_gaia','y_gaia','z_gaia'] if have(row,['x_gaia','y_gaia','z_gaia']) else 'xyz'
    if not have(row,keys):
        r['jpl_status']='no_spacecraft_xyz_for_solar_bending'
        return r
    xyz = np.array([float(row[k]) for k in keys])
    e = xyz-get_body_barycentric('sun',t).xyz.to_value('au')
    if not 0.95<np.linalg.norm(e)<1.06:
        raise ValueError('Invalid spacecraft vector, expected barycentric au')
    p = bent(positions[1],e,dist)
    r['jpl_ra_bent'], r['jpl_dec_bent'] = angles(p)
    if have(row,['ra','dec']):
        obs = vec(float(row['ra']),float(row['dec']))
        dx,dy = offset(obs,p)
        r.update(omc_e_mas=dx,omc_n_mas=dy,omc_mas=np.hypot(dx,dy))
        if have(row,['position_angle_scan']):
            a = np.deg2rad(float(row['position_angle_scan']))
            r.update(omc_al_mas=dx*np.sin(a)+dy*np.cos(a),
                     omc_ac_mas=-dx*np.cos(a)+dy*np.sin(a))
    star = propagate(row,t,xyz)
    if star is None or speed < 1e-8:
        return r
    star = bent(star,e)
    if np.dot(p,star)<0.99999:
        raise ValueError('Star too far from external prediction')
    x,y = offset(p,star)
    vx,vy = (basis(star)@velocity)*MAS
    v = np.hypot(vx,vy)
    tc = -(x*vx+y*vy)/(v*v)
    b = (x*vy-y*vx)/v
    rad = r['radius_mas_ext']
    r.update(jpl_x_mas=x,jpl_y_mas=y,tca_offset_s=tc,b_signed_mas=b,
             nominal_chord_s=(2*np.sqrt(max(rad*rad-b*b,0.))/v if np.isfinite(rad) else np.nan))
    if np.isfinite([theta,major,minor]).all():
        angle = np.deg2rad(theta)
        projection = (vy*np.cos(angle)-vx*np.sin(angle))/v
        sig = 1000/3*np.sqrt((major*projection)**2 + minor**2*max(0.,1-projection**2))
        r.update(jpl_cross_sigma_mas=sig)
        if have(row,['star_sigma_mas']) and np.isfinite(rad):
            sigma = np.hypot(sig,float(row['star_sigma_mas']))
            if sigma>0:
                # Geometry only, not a probability of detection during the transit.
                r['p_cross_only']=ndtr((rad-abs(b))/sigma)-ndtr((-rad-abs(b))/sigma)
    return r


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--cache',type=Path,default=Path('jpl_cache'))
    args=ap.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    with args.input.open(newline='',encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    if not rows:
        raise ValueError('No input data')
    groups={}
    for i,row in enumerate(rows):
        try:
            number,t = inputs(row)
            groups.setdefault(number,[]).append((i,t.tt.jd))
        except Exception as exc:
            row.update(jpl_status='error',jpl_error=str(exc)[:250])
    for number, group in groups.items():
        for k in range(0,len(group),20):
            block=group[k:k+20]
            try:
                times=Time([item[1] for item in block],format='jd',scale='tt')
                eph=external(number,times,args.cache)
            except Exception as exc:
                for i,_ in block:
                    rows[i].update(jpl_status='error',jpl_error=str(exc)[:250])
                print('Failed',number,str(exc)[:250],flush=True)
                continue
            for (i,_),ephem in zip(block,eph,strict=True):
                try:
                    rows[i].update(solve(rows[i],args.cache,ephem))
                except Exception as exc:
                    rows[i].update(jpl_status='error',jpl_error=str(exc)[:250])
            print('Processed',number,len(block),flush=True)
    with args.output.open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    if any(r['jpl_status']=='error' for r in rows):
        raise SystemExit('Some external ephemerides failed. See jpl_error.')


if __name__=='__main__':
    main()
