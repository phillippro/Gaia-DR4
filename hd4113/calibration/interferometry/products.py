"""Audit public GRAVITY visibility products for HD 4113. No astrometry inferred here."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
from astropy.io import fits
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'work'
OUT=BASE/'gravity'
TAP=BASE/'inference/gravity_products.csv'
DID='10.18727/archive/101'
def rows():
    r=sorted(csv.DictReader(TAP.open()),key=lambda x:float(x['t_min']))
    assert len(set(x['dp_id'] for x in r))==len(r)==19
    assert all(x['instrument_name']=='GRAVITY' and x['dataproduct_type']=='visibility'
               and x['dataproduct_subtype']=='uncalibrated' and x['target_name']=='HD 4113' for x in r)
    return r
def fetch():
    (OUT/'products').mkdir(parents=True,exist_ok=True)
    (OUT/'logs').mkdir(exist_ok=True)
    with (OUT/'get.curl').open('w') as f:
        for row in rows():
            s=row['dp_id']
            if (OUT/'products'/(s+'.fits')).is_file():continue
            print(f'url = "https://dataportal.eso.org/dataPortal/file/{s}"\noutput = "products/{s}.fits"',file=f)
def check():
    r=rows()
    rr=list(csv.DictReader((OUT/'rawlist.csv').open()))
    raw=[x for x in rr if x['object']=='HD 4113' and x['dp_type']=='OBJECT,DUAL']
    assert len(raw)==19 and not any('25535' in x['object'] for x in rr)
    outcome=[];arrays={}
    for k,row in enumerate(r):
        f=OUT/'products'/(row['dp_id']+'.fits')
        with fits.open(f,memmap=False) as z:
            assert all(a.verify_checksum()==1 and a.verify_datasum()==1 for a in z),f
            h=z[0].header
            assert h['ARCFILE']==f.name and h['ESO OBS PROG ID']=='114.27UV.001'
            mjd=float(row['t_min'])
            src=min(raw,key=lambda x:abs(float(x['mjd_obs'])-mjd))
            assert abs(float(src['mjd_obs'])-mjd)<.0002
            assert src['dp_id'] in str(h)
            x,y=h['ESO INS SOBJ X'],h['ESO INS SOBJ Y']
            arm=10
            v=z['OI_VIS',arm].data
            assert z['OI_VIS',arm].header['INSNAME']=='GRAVITY_SC' and len(v)==6
            lam=z['OI_WAVELENGTH',arm].data['EFF_WAVE']
            if not k:print('STA',v['STA_INDEX'].tolist(),'shape',v['VISDATA'].shape,'lam',lam[[0,-1]]*1e6,
                   'flag',v['FLAG'].mean(),'error',np.nanmedian(abs(v['VISERR'])),'vis',np.nanmedian(abs(v['VISDATA'])),flush=True)
            for name in ['VISDATA','VISERR','VISAMP','VISAMPERR','VISPHI','VISPHIERR','RVIS','RVISERR','IVIS','IVISERR',
                         'FLAG','UCOORD','VCOORD','STA_INDEX','MJD','NDIT','NVALID','PHASE_REF_COEFF','OPD_MET_FC']:
                arrays.setdefault(name,[]).append(np.array(v[name]))
            arrays.setdefault('lam',[]).append(np.array(lam))
            arrays.setdefault('xy',[]).append([x,y])
            arrays.setdefault('ft',[]).append(np.array(z['OI_VIS',20].data['VISDATA']))
            group='13' if mjd<60630 else ('17' if mjd<60631.8 else '18')
            arrays.setdefault('group',[]).append(int(group))
            info=dict(group=group,dp_id=row['dp_id'],raw_id=src['dp_id'],file=f.name,mjd=mjd,
                       mean_mjd=float(np.mean(v['MJD'])),exptime=float(row['t_exptime']),x_mas=x,y_mas=y,
                       phase_calibration=row['dataproduct_subtype'],mode=h['ESO INS MET MODE'],
                       version=h.get('ESO PRO REC1 PIPE ID',''),ndit=int(np.max(v['NDIT'])),
                       min_valid=int(np.min(v['NVALID'])),max_valid=int(np.max(v['NVALID'])),flagged=float(np.mean(v['FLAG'])),
                       sha256=hashlib.sha256(f.read_bytes()).hexdigest())
            outcome.append(info)
            print(k,src['dp_id'],group,x,y,info['min_valid'],info['max_valid'],round(info['flagged'],3),flush=True)
    assert len(set(x['raw_id'] for x in outcome))==19
    with (OUT/'manifest.csv').open('w') as stream:
        w=csv.DictWriter(stream,fieldnames=list(outcome[0]));w.writeheader();w.writerows(outcome)
    np.savez_compressed(OUT/'uncalibrated.npz',**arrays)
if __name__=='__main__':
    import sys
    if '--fetch' in sys.argv:fetch()
    else:check()
