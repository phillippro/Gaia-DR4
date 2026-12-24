"""Recover primary FITS headers from the public ESO CORALIE Legacy DR1 release.
Observation list via ESO TAP, DOI 10.18727/archive/106. Never append to old RVs.
"""
import csv,sys,json,hashlib,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'work'
OUT=WORK/'coralie'
INPUT=WORK/'inference'/'eso_cor_byname.csv'
BASE='https://dataportal.eso.org/dataPortal/file/'
QUERY="SELECT TOP 2000 * FROM ivoa.ObsCore WHERE target_name LIKE '%4113%' AND (instrument_name LIKE 'CORA%' OR obs_collection LIKE '%CORALIE%')"

def records():
    rows=sorted([r for r in csv.DictReader(INPUT.open()) if r['target_name']=='HD4113' and r['obs_collection']=='CORALIE'],key=lambda r:float(r['t_min']))
    ids=[r['dp_id'] for r in rows]
    # Only archive product IDs may become file names or curl configuration entries.
    if not all(re.fullmatch(r'ADP\.\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}', x) for x in ids):
        raise ValueError("Unexpected CORALIE data product ID")
    assert len(set(ids))==len(ids)==len(set(r['obs_creator_did'] for r in rows))==446
    assert all(r['instrument_name']=='CORALIE' and r['facility_name']=='EULER' and r['dataproduct_type']=='spectrum' for r in rows)
    return rows
def path(r):return OUT/'headers'/(r['dp_id']+'.hdr')
def head(p):
    b=p.read_bytes()
    assert b.startswith(b'SIMPLE  = ') and len(b)>=2880,p.name
    n=next((i for i in range(0,len(b)-79,80) if b[i:i+80]==b'END'+77*b' '),None)
    if n is None:raise ValueError('incomplete '+p.name)
    hdr=b[:(n//2880+1)*2880]
    assert len(hdr)%2880==0 and len(hdr)>n
    return hdr
def config():
    (OUT/'headers').mkdir(parents=True,exist_ok=True)
    (OUT/'logs').mkdir(exist_ok=True)
    lines=['header = "Range: bytes=0-115199"']
    for row in records():
        p=path(row)
        try:
            h=head(p)
            if row['dp_id'].encode() in h:continue
        except (FileNotFoundError,AssertionError,ValueError):pass
        lines.extend(['url = "'+BASE+row['dp_id']+'"','output = "headers/'+p.name+'"'])
    (OUT/'get.curl').write_text('\n'.join(lines)+'\n')
    print((len(lines)-1)//2,'headers needed')
def audit():
    from astropy.io.fits import Header
    import numpy as np
    data=[]
    for r in records():
        p=path(r)
        b=head(p)
        h=Header.fromstring(b,sep='')
        acc=int(np.frombuffer(b,dtype='>u4').sum(dtype=np.uint64))
        while acc>>32:acc=(acc&0xffffffff)+(acc>>32)
        assert acc==0xffffffff and h.get('CHECKSUM'),p.name
        assert h['OBJECT'].strip()=='HD4113' and h['INSTRUME'].strip()=='CORALIE'
        assert h['ARCFILE']==r['dp_id']+'.fits' and r['obs_creator_did'].endswith(h['ORIGFILE'])
        assert h['NAXIS']==0 and 'TDB' in h.comments['ESO QC BJD']
        assert 'km/s' in h.comments['ESO QC CCF RV']
        assert abs(h['RA']-10.803)<.025 and abs(h['DEC']+37.983)<.025
        d={'dp_id':r['dp_id'],'origin':h['ORIGFILE'],'date_obs':h['DATE-OBS'],'header_bytes':len(b),
           'sha256_primary':hashlib.sha256(b).hexdigest(),'pipeline':h['ESO PRO REC1 PIPE ID'],
           'BJD_TDB':h['ESO QC BJD'],'RV_mps':h['ESO QC CCF RV']*1000,'err_mps':h['ESO QC CCF RV ERROR']*1000,
           'mask':h['ESO QC CCF MASK'],'rv_quality':h.get('ESO QC SCIRED CHECK',-1),
           'drift_quality':h.get('ESO QC SCIRED DRIFT CHECK',-1),'observation_flag':h.get('ESO OBS QFLAG',-1),
           'saturation_check':h.get('ESO QC SATURATION CHECK',-1),
           'contrast':h.get('ESO QC CCF CONTRAST'),'fwhm_kms':h.get('ESO QC CCF FWHM'),
           'bis_kms':h.get('ESO QC CCF BIS SPAN'),'bis_error_kms':h.get('ESO QC CCF BIS SPAN ERROR'),
           'berv_kms':h.get('ESO QC BERV'),'drift_mps':h.get('ESO QC DRIFT DET0 MEAN'),
           'sat_nb':h.get('ESO QC SAT NB'),'exptime':h.get('EXPTIME'),'orig_mjd':r['t_min'],
           'fits_checksum':h.get('CHECKSUM'),'url':BASE+r['dp_id']}
        if len(p.read_bytes())==len(b): # if only primary header has been retained
            assert h['CHECKSUM']
        data.append(d)
    assert len(set(r['BJD_TDB'] for r in data))==len(data)
    with (OUT/'archive.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    from collections import Counter
    for k in ('rv_quality','drift_quality','observation_flag','saturation_check','mask','pipeline'):
        print(k,Counter(x[k] for x in data))
    for k in ('BJD_TDB','RV_mps','err_mps','fwhm_kms','bis_kms','contrast'):
        print(k,np.nanquantile([x[k] for x in data],[0,.1,.5,.9,1]))
if __name__=='__main__':
    if sys.argv[1]=='config':config()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('config or audit')
