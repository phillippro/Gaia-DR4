"""Recover public RV input files, with explicit product and per-era validation."""
from pathlib import Path
from urllib.parse import urlencode
import json,csv,sys,subprocess
from archive_headers import WORK,INPUT,OUT,QUERY,config,audit
DACE='https://spectroscopy-webapp-pg.obsuksprd2.unige.ch/target/HD4113/timeseries/radial-velocities?limit=3000&filters=%7B%7D&sort=%7B%7D'
BOX="SELECT TOP 2000 * FROM ivoa.ObsCore WHERE s_ra BETWEEN 10.70 AND 10.90 AND s_dec BETWEEN -38.10 AND -37.85 AND obs_collection='CORALIE'"
def tap(query):
    return 'https://archive.eso.org/tap_obs/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=5000,QUERY=query))
def fetch(url,destination,extra=(),*,offline=False):
    if destination.is_file():return
    if offline:raise FileNotFoundError(destination)
    destination.parent.mkdir(exist_ok=True,parents=True)
    tmp=destination.with_suffix('.download')
    subprocess.run(['curl','-fsSL','--retry','2','--max-time','300',*extra,'-o',str(tmp),url],check=True)
    if destination.suffix=='.json':
        p=json.loads(tmp.read_text())['parameters']
        assert 'rjd' in [s['variableName'] for s in p]
    else:
        rows=list(csv.DictReader(tmp.open()))
        assert len(set(r['dp_id'] for r in rows if r['target_name']=='HD4113' and r['obs_collection']=='CORALIE'))==446
    tmp.replace(destination)
def run(*,offline=False):
    fetch(tap(QUERY),INPUT,offline=offline)
    fetch(tap(BOX),OUT/'box.csv',offline=offline)
    fetch(DACE,WORK/'inference/public_rv.json',('-H','Accept: application/json'),offline=offline)
    config()
    if 'url = ' in (OUT/'get.curl').read_text():
        if offline:raise FileNotFoundError('Missing or truncated CORALIE headers in '+str(OUT/'headers'))
        subprocess.run(['curl','-fsSL','--config','get.curl','--retry','3','--parallel','--parallel-max','3','--max-time','300','--max-filesize','115200'],cwd=OUT,check=True)
    audit()
if __name__=='__main__':run()
