"""Proposed paired injection inputs for a 27-star timing trial.

Generates configurations and checksums only. It neither changes observations
nor runs a planet search. The isolated-binary signal() helper takes times
already expressed as BJD_TDB, not years or native Gaia TCB.
"""
import argparse
from collections import Counter
import hashlib
from math import cos, sin, sqrt, log10, tau, pi
from pathlib import Path
import random
from tempfile import TemporaryDirectory
from prepare import CHECK, ROOT, MJ_PER_MSUN, YEAR_D, read, save, require

REFERENCE = 2457936.875  # phase origin, BJD_TDB
AU_M = 149597870700.0
MASS = ((0.3, 3.), (3., 10.), (10., 20.), (20., 80.))
ZONES = ((0.1, 1.), (1., 5.), (5., 10.), (10., 30.))
KEY = 'snowline-design-01'


def cells(M):
    """Fixed allocation. Boxes overlap. Treat each as a separate stress test."""
    for i, limits in enumerate(MASS, 1):
        for j, zone in enumerate(ZONES, 1):
            for rep in range(2):
                yield f'broad_m{i}_a{j}', limits, zone
    for i, limits in enumerate(MASS, 1):
        for j, x in enumerate((-.225, -.075, .075), 1):
            for rep in range(2):
                yield f'local_m{i}_a{j}', limits, (2.7*M*10**x, 2.7*M*10**(x+.15))
    # At fixed a the period depends on companion mass. A broad interval
    # around M**(1/3) covers orbits near one year over the trial mass range.
    for i, limits in enumerate(MASS, 1):
        yield f'annual_m{i}', limits, (0.92*M**(1/3), 1.08*M**(1/3))
    for i, limits in enumerate(((.23,.38),(4.,6.25),(16.,25.),(70.,95.)), 1):
        yield f'boundary_m{i}', limits, (.1,30.)
    for _ in range(16):
        yield 'null', None, None


def token(text):
    return hashlib.sha256(text.encode('ascii')).hexdigest()


def design(stars, key=KEY):
    rows=[]
    for s in stars:
        M=float(s['msun'])
        for j,(cell,mrange,arange) in enumerate(cells(M)):
            code=token(f"{key}/{s['name']}/{j}")
            # Do not reveal the generating index in search products.
            rng=random.Random(int(code,16))
            row=dict(case_id=token('case/'+code)[:20],name=s['name'],cell=cell,
                     noise_key=token('noise/'+code)[:16],msun=s['msun'],m_lo='',m_hi='',
                     a_lo='',a_hi='',mj='',a_au='',period_d='',e='',cos_i='',
                     node_rad='',omega_rel_rad='',mean_anomaly_rad='',density_log10m_log10a='')
            if cell!='null':
                dm=log10(mrange[1]/mrange[0])
                da=log10(arange[1]/arange[0])
                mj=mrange[0]*10**(dm*rng.random())
                a=arange[0]*10**(da*rng.random())
                p=YEAR_D*sqrt(a**3/(M+mj/MJ_PER_MSUN))
                attrs=dict(m_lo=mrange[0],m_hi=mrange[1],a_lo=arange[0],a_hi=arange[1],
                           mj=mj,a_au=a,period_d=p,e=.85*rng.random(),
                           cos_i=2*rng.random()-1,node_rad=tau*rng.random(),
                           omega_rel_rad=tau*rng.random(),mean_anomaly_rad=tau*rng.random(),
                           density_log10m_log10a=1/(dm*da))
                row.update({field:format(val,'.11g') for field,val in attrs.items()})
            rows.append(row)
    return sorted(rows,key=lambda r:r['case_id'])


def eccentric_anomaly(mean, ecc):
    """Bracketed root for 0 <= e < 1. This is a reference implementation."""
    require(0 <= ecc < 1,'eccentricity out of range')
    target=(mean+pi)%tau-pi
    lo,hi=-pi,pi
    for _ in range(55):
        mid=(lo+hi)*0.5
        if mid-ecc*sin(mid) < target:
            lo=mid
        else:
            hi=mid
    return (lo+hi)*.5


def signal(row, jd_tdb, parallax_mas, psi_rad, light_fraction=0.0):
    """Return primary RV [m/s] and along-scan photocentre offset [mas].

    The node is measured from north toward east. Positive RV is receding.
    Use the first element at RV epochs and the second at scan epochs.
    Spectral blending, perspective, instrumental offsets, parallax motion,
    other orbits and measurement noise must be modelled separately.
    """
    if row['cell']=='null':
        return 0.,0.
    require(jd_tdb>2_000_000 and parallax_mas>0 and 0<=light_fraction<=1,'check input units')
    m, M, a, p, e, ci, node, om, ma = (float(row[f]) for f in (
        'mj','msun','a_au','period_d','e','cos_i','node_rad','omega_rel_rad','mean_anomaly_rad'))
    E=eccentric_anomaly(ma+tau*(jd_tdb-REFERENCE)/p,e)
    B=m/(m+MJ_PER_MSUN*M)
    b=sqrt(1-e*e)
    u,v=cos(E)-e,b*sin(E)
    x,y=u*cos(om)-v*sin(om),u*sin(om)+v*cos(om)
    east=x*sin(node)+y*ci*cos(node)
    north=x*cos(node)-y*ci*sin(node)
    al=parallax_mas*a*(light_fraction-B)*(east*sin(psi_rad)+north*cos(psi_rad))
    # The primary is on the opposite side of the barycentre from the companion.
    dy_dt=tau*(b*cos(E)*cos(om)-sin(E)*sin(om))/(p*(1-e*cos(E)))
    rv=-B*a*sqrt(1-ci*ci)*dy_dt*AU_M/86400
    return rv,al


def validate(rows):
    require(len({r['case_id'] for r in rows})==len(rows)==2160,'case IDs')
    require(len({r['noise_key'] for r in rows})==2160,'independent random seeds')
    tally=Counter((r['name'], r['cell'].split('_')[0]) for r in rows)
    for name in {r['name'] for r in rows}:
        require([tally[name,k] for k in ('broad','local','annual','boundary','null')]
                == [32,24,4,4,16], 'allocation '+name)
    for r in rows:
        if r['cell']=='null':
            require(all(r[k]=='' for k in ('mj','period_d','a_au','e')),'null parameters')
            continue
        for k,lo,hi in [('mj','m_lo','m_hi'),('a_au','a_lo','a_hi')]:
            require(float(r[lo])<=float(r[k])<float(r[hi]),'cell bounds')
        mt=float(r['msun'])+float(r['mj'])/MJ_PER_MSUN
        q=mt*(float(r['period_d'])/YEAR_D)**2/float(r['a_au'])**3
        require(abs(q-1)<2e-9,'period mismatch')
    print('Verified 1,728 dark-companion inputs and 432 nulls. No injections fitted.')


def write_design(out,rows):
    save(out/'truth.tsv', rows)
    save(out/'case_index.tsv', [{k:r[k] for k in ('case_id','name')} for r in rows])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='new output directory. Default checks the supplied design')
    p.add_argument('--key',default=KEY,help='change only when writing a new trial with --out')
    opt=p.parse_args()
    if not opt.out and opt.key!=KEY: p.error('use --out for a different key')
    rows=design(list(read(CHECK/'pilot27.tsv')),opt.key)
    validate(rows)
    if opt.out:
        opt.out.mkdir(parents=True,exist_ok=False)
        write_design(opt.out,rows)
        return
    with TemporaryDirectory() as d:
        write_design(Path(d),rows)
        for f in Path(d).glob('*.tsv'):
            require(f.read_bytes()==(ROOT/'trial_inputs'/f.name).read_bytes(),f.name+' changed')
        print('Both tables reproduced. Keep truth separate from search outputs.')


if __name__=='__main__':
    main()
