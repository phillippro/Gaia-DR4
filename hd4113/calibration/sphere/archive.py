"""Inventory public SPHERE IRDIS exposures for HD 4113. No team inputs."""
import csv
from collections import defaultdict
from pathlib import Path
import re
import json
import argparse
from urllib.parse import urlencode

WORK=Path(__file__).resolve().parents[1]/"work"
OUT=WORK/"sphere"
NIGHTS=("2016-07-20","2018-07-30","2018-07-31","2019-10-18","2017-08-14","2017-09-02","2017-09-01","2015-10-08","2015-10-07")
BASE="https://dataportal.eso.org/dataPortal/file/"
RAW_QUERY="""SELECT TOP 10000 instrument,prog_id,object,dp_id,mjd_obs,dp_type,dp_tech,release_date,exp_start,exposure,filter_path,ins_mode,prog_title,access_estsize,access_url,ob_name,tel_ambi_fwhm_start,tel_airm_start,pi_coi FROM dbo.raw WHERE ra BETWEEN 10.78 AND 10.825 AND dec BETWEEN -38.00 AND -37.96 AND dp_cat='SCIENCE' ORDER BY mjd_obs DESC"""
def tap(query):
    return "https://archive.eso.org/tap_obs/sync?"+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query))

def metadata():
    f=OUT/'eso_metadata.csv'
    if not f.is_file(): f=WORK/'publication/eso_metadata.csv'
    with f.open() as file:
        rows=[r for r in csv.DictReader(file) if r['instrument']=='SPHERE' and r['exp_start'][:10] in NIGHTS
              and r['dp_tech']=='IMAGE,DUAL,CORONOGRAPHY' and r['dp_type'] in ('OBJECT,CENTER','OBJECT,FLUX','OBJECT','SKY')]
    for r in rows:
        assert r['access_url']==BASE+r['dp_id']
        assert re.fullmatch(r'SPHER\.[0-9T:.-]+',r['dp_id'])
    return sorted(rows,key=lambda r:r['mjd_obs'])

def rawfile(row):
    return OUT/'raw'/(row['dp_id']+'.raw')

def complete(row):
    p=rawfile(row)
    # ESO access_estsize in decimal kB, rounded up or down by the archive.
    return p.is_file() and abs(p.stat().st_size-int(row["access_estsize"])*1000)<1100

def write_config(rows,path):
    with path.open('w') as file:
        todo=[]
        for row in rows:
            if complete(row): continue
            p=rawfile(row)
            if p.exists(): raise ValueError('Incomplete transmission '+p.name)
            todo.append(row)
            file.write('url = "'+row['access_url']+'"\noutput = "raw/'+p.name+'"\n')
    return len(todo)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',action='store_true')
    p.add_argument('--url',action='store_true')
    p.add_argument('--skip',nargs='*',default=[])
    args=p.parse_args()
    if args.url: print(tap(RAW_QUERY));return
    rows=metadata()
    print(len(rows),'exposures')
    for night in NIGHTS:
        day=[r for r in rows if r['exp_start'].startswith(night)]
        print(night,len(day),sum(complete(r) for r in day),int(sum(int(r['access_estsize']) for r in day)/1000),'MB')
    if args.config:
        (OUT/'raw').mkdir(parents=True,exist_ok=True)
        (OUT/'logs').mkdir(exist_ok=True)
        priority=['SKY','OBJECT,CENTER','OBJECT,FLUX','OBJECT']
        series=sorted([r for r in rows if r['dp_id'] not in args.skip],key=lambda r:(NIGHTS.index(r['exp_start'][:10]),priority.index(r['dp_type']),r['mjd_obs']))
        print('In configuration',write_config(series, OUT/'logs/raw.curl'))

FLAT_QUERY="""SELECT TOP 10000 instrument,prog_id,object,dp_id,mjd_obs,dp_type,dp_tech,release_date,exp_start,exposure,filter_path,ins_mode,access_estsize,access_url,ob_name,det_dit,det_ndit,tpl_id,tpl_start,tpl_expno,tpl_nexp FROM dbo.raw WHERE instrument='SPHERE' AND dp_cat='CALIB' AND dp_tech LIKE 'IMAGE,DUAL%' AND (dp_type='FLAT,LAMP' OR dp_type='OBJECT,ASTROMETRY') AND filter_path IN ('B_H,D_H23','B_J,D_J23','B_Ks,D_K12','B_Y,D_Y23') AND ((mjd_obs BETWEEN 57578 AND 57601) OR (mjd_obs BETWEEN 57963 AND 58015) OR (mjd_obs BETWEEN 58317 AND 58343) OR (mjd_obs BETWEEN 58762 AND 58787)) ORDER BY mjd_obs"""
def flat_metadata():
    sequences=defaultdict(list)
    for filename in ('flats.csv','flats15.csv'):
      with (OUT/'cal'/filename).open() as f:
        for r in csv.DictReader(f):
            if r['dp_type']=='FLAT,LAMP':
                sequences[r['filter_path'],r['tpl_start']].append(r)
    selected={}
    for row in metadata():
        night=row['exp_start'][:10]
        if night in selected: continue
        def rank(rs):
            return abs(float(rs[0]['mjd_obs'])-float(row['mjd_obs']))
        groups=[rs for (f,t),rs in sequences.items() if f==row['filter_path']
                and len(rs)==5 and len(set(r['exposure'] for r in rs))>=4 and rank(rs)<5 and int(rs[0]['det_ndit'])>=10]
        selected[night]=min(groups,key=lambda rs:(int(rs[0]['det_ndit'])>10,rank(rs)))
        for r in selected[night]:
            assert r["access_url"]==BASE+r['dp_id'] and re.fullmatch(r'SPHER\.[0-9T:.-]+',r['dp_id'])
    return selected

if __name__=='__main__':main()
