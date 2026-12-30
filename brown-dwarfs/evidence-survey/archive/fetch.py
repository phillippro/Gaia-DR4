"""Retrieve named STScI products used in the relative-position study.
The analysis uses local paths under BD_JWST and never silently replaces an input.
"""
from pathlib import Path
import json,os,hashlib,subprocess,csv
from urllib.parse import quote
HERE=Path(__file__).resolve().parent
DATA=Path(os.environ.get('BD_JWST',HERE/'products'))
DATA.mkdir(exist_ok=True,parents=True)
MAST='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'
MIRI=['jw01413-c'+str(i)+'_t006_miri_f'+f+'c-mask'+f+'_i2d.fits' for i,f in zip((1012,1013,1014),('1065','1140','1550'))]
PSFS=['jw014130'+str(i+51)+'001_04101_00001_mirimage_c'+str(1012+i%3)+'_psfsub.fits' for i in range(6)]
NIR='jw06362-o003_t013_nirspec_g395h-f290lp_s3d.fits'
QUERY="SELECT DISTINCT obs_collection,obs_id,instrument_name,dataproduct_type,calib_level,target_name,s_ra,s_dec,s_resolution,t_min,t_max,t_exptime,em_min,em_max,em_res_power FROM ivoa.obscore WHERE obs_collection IN ('HST','JWST') AND (s_ra BETWEEN 290.86 AND 290.93 AND s_dec BETWEEN 33.20 AND 33.25)"
TAP='https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote(QUERY,safe="()")
def get(file,url):
    if file.exists():return
    tmp=file.with_suffix('.part')
    subprocess.run(['curl','-fL','--connect-timeout','20','--max-time','1800','--retry','2',url,'-o',str(tmp)],check=True)
    tmp.replace(file)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
if __name__=='__main__':
    for n in MIRI+PSFS+[NIR]:
        p=DATA/n;get(p,MAST+n)
        print(n,p.stat().st_size,sha(p))

