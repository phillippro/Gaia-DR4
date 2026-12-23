"""Targeted imaging search. Queries are all read-only. Run from five/imaging."""
import csv, io, time, os, math, hashlib, argparse
import concurrent.futures as cf
from pathlib import Path
import requests

def sample():
    # Use 2017.5 reference epoch from parent, rather than a selected orbit.
    with open('../../results/priority_rv.csv', encoding='utf-8-sig') as f:
        ids = {x['source_id'] for x in csv.DictReader(f)}
    with open('../../parent.csv', encoding='utf-8-sig') as f:
        matches = [r for r in csv.DictReader(f) if r['source_id'] in ids]
    assert len(matches)==5
    stars=[]
    for r in matches:
        ra,de=float(r['ra']),float(r['dec'])
        r0=ra-17.5*float(r['pmra'])/3600000/math.cos(math.radians(de))
        d0=de-17.5*float(r['pmdec'])/3600000
        stars.append((int(r['hip']),round(r0,8),round(d0,8)))
    return sorted(stars,key=lambda s:s[0]!=62350)

def write(name,rows):
    with open(name,'w',newline='',encoding='utf-8') as f:
        o=csv.DictWriter(f,fieldnames=list(rows[0]))
        o.writeheader();o.writerows(rows)

def fetch(base,params,key,cache):
    p=cache/key
    if not p.exists():
        response=requests.get(base,params=params,timeout=70)
        response.raise_for_status()
        p.write_bytes(response.content)
    return p.read_bytes()

ESO='https://archive.eso.org/tap_obs/sync'
KOA='https://koa.ipac.caltech.edu/TAP/sync'
MAST='https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync'
CADC='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync'
HST='https://hst.esac.esa.int/tap-server/tap/sync'
def queries(ra,de):
    c=f"CIRCLE('ICRS',{ra},{de},0.033333334)"
    geom=f"1=CONTAINS(POINT('ICRS',ra,dec),{c})"
    fields='obs_collection,instrument_name,obs_id,target_name,s_ra,s_dec,t_min,dataproduct_type'
    obs=f'SELECT TOP 500 {fields} FROM ivoa.ObsCore WHERE '
    cen=f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),{c})"
    fov=f"1=INTERSECTS(s_region,CIRCLE('ICRS',{ra},{de},0.005))"
    def box(a,b,r):
        h=r/math.cos(math.radians(de))
        return f"{a} BETWEEN {ra-h:.8f} AND {ra+h:.8f} AND {b} BETWEEN {de-r:.8f} AND {de+r:.8f}"
    yield 'ESO_raw',ESO,'SELECT TOP 500 instrument,dp_id,prog_id,target,ra,dec,mjd_obs,dp_tech FROM dbo.raw WHERE '+box("ra","dec",2/60)
    for inst in ['nirc2','nirc','osiris']:
        yield 'Keck_'+inst,KOA,f"SELECT TOP 500 koaid,date_obs,targname,ra,dec FROM koa_{inst} WHERE "+geom
    yield 'MAST',MAST,obs+box("s_ra","s_dec",7/60)+" AND obs_collection IN ('HST','JWST','HLA')"
    yield 'CADC_field',CADC,obs+fov+" AND obs_collection IN ('GEMINI','CFHT','HST','JWST','HSTHLA','GSA','SUBARU')"
    yield 'HST_field',HST,obs+fov
    

def process(job):
    hip,ra,de,label,url,query,cache=job
    params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':query}
    key=f"{label}_{hip}_{hashlib.sha256(query.encode()).hexdigest()[:8]}.csv"
    summary=dict(hip=hip,ra_j2000=ra,dec_j2000=de,archive=label,n_records=None,status='FAILED',url=url,adql=query,sha256='')
    try:
        data=fetch(url,params,key,cache)
        if url==MAST and not data.strip():
            count_params=params.copy()
            count_params['QUERY']='SELECT COUNT(*) AS n FROM '+query.split(' FROM ')[1]
            data=fetch(url,count_params,key+'.count',cache)
            check=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
            if len(check)==1 and int(check[0]['n'])==0:
                summary.update(n_records=0,status='OK',adql=count_params['QUERY'],sha256=hashlib.sha256(data).hexdigest())
                print(label,hip,0,[],flush=True)
                return summary,[]
            raise ValueError('Unable to verify empty MAST result')
        table=csv.DictReader(io.StringIO(data.decode('utf-8-sig')))
        if not table.fieldnames or len(table.fieldnames)<4 or not {'ra','s_ra'}&set(k.lower() for k in table.fieldnames):
            raise ValueError('Non-table result '+repr(data[:180]))
        rows=list(table)
        summary.update(n_records=len(rows),status='TRUNCATED' if len(rows)>=500 else 'OK',sha256=hashlib.sha256(data).hexdigest())
        print(label,hip,len(rows),rows[:1],flush=True)
        return summary,rows
    except Exception as exc:
        print(label,hip,str(exc)[:240],flush=True)
        summary['status']='ERROR '+str(exc).split(' ')[0][:15]
        return summary,[]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
    jobs=[(hip,r,d,*q,args.cache) for hip,r,d in sample() for q in queries(r,d)]
    with cf.ThreadPoolExecutor(args.workers) as pool:
        results=list(pool.map(process,jobs))
    write('archive_log.csv',[s for s,rows in results])
    for s,rows in results:
        if rows:
            if s['archive']=='MAST':
                # Suppress duplicate visits and log the closest field centre.
                rows.sort(key=lambda q: (float(q['s_ra'])-s['ra_j2000'])**2*math.cos(math.radians(s['dec_j2000']))**2+(float(q['s_dec'])-s['dec_j2000'])**2)
                rows=rows[:1]
            write('footprint_%s_%s.csv'%(s['archive'],s['hip']),rows)

if __name__=='__main__':main()
