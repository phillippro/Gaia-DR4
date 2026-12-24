"""Download metadata and the uncalibrated vlti/GRAVITY OIFITS2 products."""
import csv,json,subprocess
from pathlib import Path
from urllib.parse import urlencode
from products import TAP,OUT,check,fetch
Q={
    TAP:"SELECT TOP 1000 * FROM ivoa.ObsCore WHERE s_ra BETWEEN 10.78 AND 10.83 AND s_dec BETWEEN -38.01 AND -37.96 AND (instrument_name LIKE 'GRAV%' OR facility_name LIKE '%VLTI%')",
    OUT/'commission.csv':"SELECT TOP 4000 * FROM ivoa.ObsCore WHERE t_min BETWEEN 60626.8 AND 60632.6 AND instrument_name LIKE 'GRAV%'",
    OUT/'rawlist.csv':"SELECT TOP 5000 instrument,prog_id,object,dp_id,mjd_obs,dp_type,dp_cat,dp_tech,release_date,exp_start,exposure,filter_path,ins_mode,access_estsize,access_url,ob_name,ra,dec FROM dbo.raw WHERE instrument='GRAVITY' AND mjd_obs BETWEEN 60626.8 AND 60632.6 ORDER BY mjd_obs"
}
def run():
    for p,q in Q.items():
        if p.exists():continue
        p.parent.mkdir(exist_ok=True,parents=True)
        url='https://archive.eso.org/tap_obs/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',MAXREC=5000,FORMAT='csv',QUERY=q))
        subprocess.run(['curl','-fsSL','--retry','2','-o',str(p),url],check=True)
    fetch()
    if (OUT/'get.curl').stat().st_size>0:
        subprocess.run(['curl','-fsSL','--retry','3','--parallel','--parallel-max','2','--config','get.curl'],cwd=OUT,check=True)
    check()
if __name__=='__main__':run()
