#!/usr/bin/env python3
"""Gaia DR4 resolved brown dwarf candidate search and epoch downloads.
Python 3.10+   python -m pip install numpy astropy requests
python gaia_dr4_bd.py --test
python gaia_dr4_bd.py --benchmark --out controls
python gaia_dr4_bd.py --limit 20 --out pilot
python gaia_dr4_bd.py --pairs literature.csv --out external
CSV headers: id1,id2 (decimal DR4 identifiers, never floats). Include known
wide binaries here. Discovery is limited to NSS resolved pairs. The absolute
magnitude and colour cuts are exploratory, not evidence of substellar mass.
Repeat a command to resume. Use a new output folder for a new selection.
Schema: https://gaia.aip.de/metadata/gaiadr4/nss_resolved_pair/
        https://gaia.aip.de/metadata/gaiadr4/epoch_astrometry/
"""
import argparse, csv, gzip, hashlib, io, math, time, zipfile
from pathlib import Path
import numpy as np
import requests
from astropy.table import Table
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

TAPS = ['https://gaia.aip.de/tap','https://gea.esac.esa.int/tap-server/tap']
DL = 'https://gea.esac.esa.int/data-server/data'
CONTROLS = [('6412596012147286784','6412596012148550528','epsilon Indi Ba/Bb'),
            ('5353626573563200384','5353626573566855040','Luhman 16 A/B')]
http = requests.Session()
http.mount('https://', HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,
    status_forcelist=[429,500,502,503,504],allowed_methods=['GET','POST'])))

def sid(x):
    s = str(x).strip()
    if not s.isdecimal() or not 0 < int(s) < 2**63:
        raise ValueError('Invalid or rounded source ID: '+s)
    return str(int(s))

def query(a):
    cuts = ' OR '.join(f"""(s{i}.phot_g_mean_mag + 5*LOG10(p.parallax)-10 > {a.mg}
      AND s{i}.phot_g_mean_mag-s{i}.phot_rp_mean_mag > {a.colour})""" for i in (1,2))
    return f"""SELECT TOP {a.limit} p.source_id AS id1, p.source_id_secondary AS id2,
 p.parallax AS plx, p.solution_type, p.flags,
 s1.phot_g_mean_mag AS g1, s1.phot_rp_mean_mag AS rp1,
 s2.phot_g_mean_mag AS g2, s2.phot_rp_mean_mag AS rp2
FROM gaiadr4.nss_resolved_pair AS p
LEFT OUTER JOIN gaiadr4.gaia_source AS s1 ON s1.source_id=p.source_id
LEFT OUTER JOIN gaiadr4.gaia_source AS s2 ON s2.source_id=p.source_id_secondary
WHERE p.parallax > {1000/a.pc} AND ({cuts})
ORDER BY p.source_id, p.source_id_secondary"""

def discover(a):
    q = query(a)
    (a.out/'search.adql').write_text(q)
    for base in ([a.tap] if a.tap else TAPS):
        try:
            r = http.post(base.rstrip('/')+'/sync',data=dict(REQUEST='doQuery',
                LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=a.limit),timeout=(15,300))
            r.raise_for_status()
            rows = csv.DictReader(io.StringIO(r.content.decode('utf-8-sig')))
            if not {'id1','id2','plx'} <= {x.lower() for x in rows.fieldnames or []}:
                raise ValueError(r.text[:250])
            data = [{k.lower():v for k,v in row.items()} for row in rows]
            (a.out/'catalogue.csv').write_bytes(r.content)
            (a.out/'mirror.txt').write_text(base)
            print('Catalogue rows:',len(data),'TOP-limited pilot. Check service limits.')
            return data
        except Exception as e:
            print(base,e)
    raise RuntimeError('No TAP result. Inspect search.adql or use --pairs.')

def candidates(rows,a):
    seen=set()
    for row in rows:
        x,y = sid(row['id1']),sid(row['id2'])
        key=tuple(sorted((x,y),key=int))
        if x==y or key in seen:
            continue
        seen.add(key)
        label=row.get('label','external')
        if 'plx' in row:
            hits=[]
            for i,z in [('1',x),('2',y)]:
                try:
                    g=float(row['g'+i])
                    if (g+5*math.log10(float(row['plx']))-10>a.mg and
                            g-float(row['rp'+i])>a.colour):
                        hits.append(z)
                except (TypeError,ValueError):
                    pass
            label='candidate '+(','.join(hits) or 'review photometry')
        yield x,y,label

def unpack(raw):
    if raw.startswith(b'\x1f\x8b'):
        yield from unpack(gzip.decompress(raw))
    elif raw.startswith(b'PK'):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for f in z.infolist():
                if not f.is_dir():
                    yield from unpack(z.read(f))
    else:
        yield raw

def audit(raw,z):
    errors=[]
    for blob in unpack(raw):
        try:
            fmt='fits' if blob.startswith(b'SIMPLE') else 'votable'
            t=Table.read(io.BytesIO(blob),format=fmt)
            t.rename_columns(t.colnames,[k.lower() for k in t.colnames])
            if not len(t) or {sid(v) for v in t['source_id']}!={z}:
                raise ValueError('Empty product or source ID mismatch')
            counts={}
            for row in t:
                def arr(k):
                    return np.atleast_1d(np.ma.asarray(row[k],dtype=float).filled(np.nan))
                time_ns,angle,al,used=map(arr,['obs_time_tcb','scan_pos_angle',
                                               'centroid_pos_al','used_by_agis_al'])
                ok=np.isfinite(time_ns)&np.isfinite(angle)&np.isfinite(al)&(used==1)
                n=int(ok.sum())
                clean=all(arr(k)[0]==0 for k in ['multipeak','blended'])
                key=int(row['transit_id'])
                counts[key]=max(counts.get(key,0),int(n>0)+int(n>=4)+int(n>=4 and clean))
            return [len(t),len(counts)]+[sum(v>=i for v in counts.values()) for i in (1,2,3)]
        except Exception as e:
            errors.append(str(e)[:160])
    raise ValueError('Unverified epoch product: '+' | '.join(errors)[:350])

def fetch(a,z):
    path=a.out/(z+'.raw')
    if path.exists():
        raw=path.read_bytes()
        try:
            return audit(raw,z),raw
        except ValueError:
            path.replace(path.with_suffix('.invalid'))
    errors=[]
    for fmt in ('votable','fits'):
        try:
            params=dict(ID=z,RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',
                        DATA_STRUCTURE='INDIVIDUAL',USE_ZIP_ALWAYS='true',VALID_DATA='false',FORMAT=fmt)
            r=http.get(a.datalink,params=params,timeout=(15,180))
            r.raise_for_status()
            result=audit(r.content,z)
            tmp=path.with_suffix('.part')
            tmp.write_bytes(r.content)
            tmp.replace(path)
            return result,r.content
        except Exception as e:
            errors.append(str(e))
    raise RuntimeError(' / '.join(errors))

def run(a):
    a.out.mkdir(parents=True,exist_ok=True)
    if a.benchmark:
        rows=[dict(id1=x,id2=y,label=l) for x,y,l in CONTROLS]
    elif a.pairs:
        with a.pairs.open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
    else:
        rows=discover(a)
    pairs=list(candidates(rows,a))
    status={}
    both=0
    with (a.out/'sources.csv').open('w',newline='') as sf,(a.out/'pairs.csv').open('w',newline='') as pf:
        s,p=csv.writer(sf),csv.writer(pf)
        s.writerow(['source_id','status','rows','transits','valid','standard','strict','sha256','error'])
        p.writerow(['id1','id2','label','status1','status2','both_valid'])
        for x,y,label in pairs:
            for z in (x,y):
                if z in status:
                    continue
                try:
                    stats,raw=fetch(a,z)
                    status[z]='valid' if stats[2] else 'no_valid_transit'
                    s.writerow([z,status[z],*stats,hashlib.sha256(raw).hexdigest(),''])
                except Exception as e:
                    status[z]='pending'
                    s.writerow([z,'pending',*['']*6,str(e)])
                    print(z,e)
                sf.flush()
            u,v=status[x],status[y]
            flag='pending' if 'pending' in (u,v) else str(u==v=='valid')
            both+=flag=='True'
            p.writerow([x,y,label,u,v,flag])
            pf.flush()
    print('Pairs:',len(pairs),'both valid:',both,'pending sources:',list(status.values()).count('pending'))
    if 'pending' in status.values():
        raise SystemExit(2)

def test(a):
    z,y,_=CONTROLS[0]
    t=Table(dict(source_id=[int(z)]*4,transit_id=[1,2,3,3],
        obs_time_tcb=[[1,2,3,4]]*4,scan_pos_angle=[[20.]*4]*4,
        centroid_pos_al=[[1.]*4]*4,used_by_agis_al=np.array([[1]*4,[1]*4,[1,0,0,0],[1,0,0,0]],bool),
        blended=[False,True,False,False],multipeak=[False]*4))
    for fmt in ('votable','fits'):
        b=io.BytesIO()
        t.write(b,format=fmt)
        out=io.BytesIO()
        with zipfile.ZipFile(out,'w') as f:
            f.writestr('sample',gzip.compress(b.getvalue()))
        assert audit(out.getvalue(),z)==[4,3,3,2,1]
        try:
            audit(out.getvalue(),y)
        except ValueError:
            pass
        else:
            raise AssertionError('wrong source accepted')
    assert len(list(candidates([dict(id1=z,id2=y),dict(id1=y,id2=z)],a)))==1
    print('Offline checks passed')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--benchmark',action='store_true')
    mode.add_argument('--pairs',type=Path)
    mode.add_argument('--test',action='store_true')
    ap.add_argument('--out',type=Path,default=Path('bd_dr4'))
    ap.add_argument('--limit',type=int,default=20)
    ap.add_argument('--pc',type=float,default=100)
    ap.add_argument('--mg',type=float,default=16)
    ap.add_argument('--colour',type=float,default=1.4)
    ap.add_argument('--tap',help='TAP base URL without /sync')
    ap.add_argument('--datalink',default=DL,help='ESA-compatible data endpoint')
    args=ap.parse_args()
    if args.limit<1 or args.pc<=0 or not all(map(math.isfinite,[args.pc,args.mg,args.colour])):
        ap.error('Use positive distance and row limit and finite cuts')
    test(args) if args.test else run(args)
