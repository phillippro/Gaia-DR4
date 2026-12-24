"""Archive access, audit trail and public-only inventory. No team velocities."""
import argparse
import csv
import json
from pathlib import Path
from urllib.parse import urlencode
from archive import OUT,WORK,RAW_QUERY,FLAT_QUERY,tap,metadata,rawfile,flat_metadata,NIGHTS,BASE
from extract import paths,inventory,sha
FIELDS=["SPHER.2016-07-18T10:38:11.208","SPHER.2017-08-10T09:32:52.893","SPHER.2017-08-11T05:11:35.604","SPHER.2018-08-07T09:54:40.367","SPHER.2018-08-07T09:55:39.033","SPHER.2019-10-25T23:39:39.673","SPHER.2019-10-25T23:40:25.552","SPHER.2015-11-29T02:32:41.178","SPHER.2016-09-16T04:13:47.162","SPHER.2017-09-29T01:53:25.213","SPHER.2017-11-04T01:01:33.724","SPHER.2018-09-17T01:00:58.577","SPHER.2019-09-07T09:37:03.953"]
QUERIES={"flats15.csv":"SELECT TOP 10000 instrument,prog_id,object,dp_id,mjd_obs,dp_type,dp_tech,release_date,exp_start,exposure,filter_path,ins_mode,access_estsize,access_url,ob_name,det_dit,det_ndit,tpl_id,tpl_start,tpl_expno,tpl_nexp FROM dbo.raw WHERE instrument='SPHERE' AND dp_cat='CALIB' AND dp_tech LIKE 'IMAGE,DUAL%' AND (dp_type='FLAT,LAMP' OR dp_type='OBJECT,ASTROMETRY') AND filter_path = 'B_Ks,D_K12' AND (mjd_obs BETWEEN 57293 AND 57312) ORDER BY mjd_obs","field_gaia3.csv":"SELECT TOP 2000 source_id,ra,dec,ref_epoch,ra_error,dec_error,pmra,pmdec,pmra_error,pmdec_error,parallax,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',5.99,-72.091,0.005))","field_bright.csv":"SELECT TOP 5000 source_id,ra,dec,ref_epoch,ra_error,dec_error,pmra,pmdec,pmra_error,pmdec_error,parallax,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',5.99,-72.091,0.005)) AND phot_g_mean_mag < 17.5 ORDER BY phot_g_mean_mag","tuc.csv":"SELECT TOP 12000 instrument,prog_id,object,dp_id,mjd_obs,dp_type,dp_tech,release_date,exp_start,exposure,filter_path,ins_mode,access_estsize,access_url,ob_name,det_dit,det_ndit,tpl_id,tpl_start,ra,dec,dp_cat FROM dbo.raw WHERE instrument='SPHERE' AND dp_tech LIKE 'IMAGE,DUAL%' AND filter_path LIKE '%H23%' AND (dp_type='OBJECT,ASTROMETRY' OR (ra BETWEEN 5.5 AND 6.5 AND dec BETWEEN -72.3 AND -71.8) OR ob_name LIKE '%47Tuc%') AND mjd_obs BETWEEN 57000 AND 59200 ORDER BY mjd_obs"}
QUERIES.update({'flats.csv':FLAT_QUERY,'eso_metadata.csv':RAW_QUERY})
def fields():
    rows={r['dp_id']:r for r in csv.DictReader((OUT/'cal/tuc.csv').open())}
    return [rows[k] for k in sorted(FIELDS)]
def urls():
    (OUT/'cal').mkdir(exist_ok=True,parents=True)
    for k,q in QUERIES.items():
        if k.startswith('field_'):
            url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
        else:url=tap(q)
        path=k if k=='eso_metadata.csv' else 'cal/'+k
        print("curl -fsSL '"+url+"' --retry 3 -o '"+path+"'")
def manifest():
    allrows=inventory(NIGHTS)+fields()
    assert len(set(x['dp_id'] for x in allrows))==len(allrows)
    results=[]
    for row in allrows:
        src=rawfile(row)
        if row['dp_id'] in FIELDS:
            info=json.loads((OUT/'fields'/(row['dp_id']+'.json')).read_text())
            h=info
            digest=info['sha256'];crop='';check=info.get('checksum','see original')
            role='field'
        else:
            cropped,meta=paths(row)
            info=json.loads(meta.read_text());h=info['header'];digest=info['source_sha256']
            crop=info['crop_sha256'];check=h.get('CHECKSUM','')
            role='flat' if row['dp_type']=='FLAT,LAMP' else 'target'
        assert row['access_url']==BASE+row['dp_id']
        size=src.stat().st_size if src.is_file() else info.get('bytes')
        results.append(dict(role=role,dp_id=row['dp_id'],programme=row['prog_id'],type=row['dp_type'],
            filter=row['filter_path'],mjd=row['mjd_obs'],bytes=size,source_sha256=digest,
            crop_sha256=crop,fits_checksum=check,url=row['access_url']))
    with (OUT/'inventory.csv').open('w') as fp:
        w=csv.DictWriter(fp,fieldnames=list(results[0]))
        w.writeheader();w.writerows(results)
    print('inventory',len(results),'files')
def download():
    (OUT/'raw').mkdir(exist_ok=True,parents=True)
    (OUT/'logs').mkdir(exist_ok=True)
    count=0
    with (OUT/'logs/all.curl').open('w') as f:
        for r in inventory(NIGHTS)+fields():
            assert r['access_url']==BASE+r['dp_id'] and r['dp_id'].startswith('SPHER.')
            p=rawfile(r)
            if p.exists():continue
            if r['dp_id'] not in FIELDS and all(k.is_file() for k in paths(r)):continue
            f.write('url = "'+r['access_url']+'"\noutput = "raw/'+p.name+'"\n')
            count+=1
    print('pending',count)
def verify():
    rows=list(csv.DictReader((OUT/'inventory.csv').open()))
    assert len(rows)==241 and len(set(r['dp_id'] for r in rows))==241
    nraw=0
    for r in rows:
        if r['role']=='field':
            assert r['source_sha256']==sha(rawfile(r))
            nraw+=1
        else:
            p,f=paths(r)
            assert r['crop_sha256']==sha(p)
            assert r['source_sha256']==json.loads(f.read_text())['source_sha256']
            if rawfile(r).is_file() and rawfile(r).stat().st_size!=int(r['bytes']):raise IOError('file changed')
    print(len(rows)-nraw,'verified cutouts and',nraw,'verified field sources')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['urls','manifest','download','verify'])
    opt=parser.parse_args()
    globals()[opt.action]()
