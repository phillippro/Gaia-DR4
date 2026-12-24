"""Verify ESO public IRDIS raw exposures and retain the central regions in both beams."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import io
import json
import subprocess
import time
from pathlib import Path

from astropy.io import fits
import numpy as np
from archive import OUT,NIGHTS,metadata,flat_metadata,rawfile,complete

# Centre in a typical raw image is near column 480 (or 1504), row 520.
X0,Y0,SIZE=320,360,320
CACHE=OUT/'crops'
KEYS=('DATE-OBS MJD-OBS EXPTIME LST RA DEC CHECKSUM DATASUM'.split() + ['ESO '+k for k in (
  'DET NDIT','DET SEQ1 REALDIT','DET FRAM UTC','DET DITDELAY','DET CHIP1 GAIN',
  'INS1 DITH POSX','INS1 DITH POSY','INS1 FILT NAME','INS1 OPTI1 NAME','INS1 OPTI2 NAME',
  'INS4 FILT2 NAME','INS4 DROT2 RA','INS4 DROT2 DEC','INS4 DROT2 BEGIN','INS4 DROT2 END',
  'INS4 DROT2 MODE','INS4 COMB ROT','INS4 DROT2 POSANG','OCS WAFFLE ORIENT','OCS WAFFLE AMPL',
  'TEL PARANG START','TEL PARANG END','TEL GEOELEV','TEL GEOLAT','TEL ALT','TEL AZ','TEL AIRM START',
  'TEL AMBI FWHM START','DPR TYPE','DPR TECH','SEQ ARM','OBS ID','TPL START','PROG ID',
  'INS COMB IFLT','DET FRAM TYPE','TEL TARG ALPHA','TEL TARG DELTA','TEL TARG PMA','TEL TARG PMD')])
def paths(r):
    return tuple(CACHE/(r['dp_id']+ext) for ext in ['.npy','.json'])

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as fd:
        for b in iter(lambda:fd.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def fits_sum(data):
    # Verify as supplied. FITS readers may normalize ESO engineering cards with
    # nonstandard lower-case exponents, changing the checksum of a re-serialized header.
    if len(data) % 2880: raise IOError("Truncated FITS block")
    result=int(np.frombuffer(data,dtype=">u4").sum(dtype=np.uint64))
    while result>0xffffffff: result=(result&0xffffffff)+(result>>32)
    return result

def extract(r):
    t=time.monotonic()
    src=rawfile(r)
    target,meta=paths(r)
    if meta.is_file() and target.is_file():return r['dp_id'],'cached'
    if not complete(r):return r['dp_id'],'absent'
    with src.open('rb') as f:
        raw=subprocess.run(['gzip','-dc'],stdin=f,capture_output=True,check=True).stdout
    with fits.open(io.BytesIO(raw),memmap=False) as f:
        primary=f[0]; h=primary.header
        start=primary.fileinfo()['datLoc']
        end=start+primary.fileinfo()['datSpan']
        actual=fits_sum(memoryview(raw)[:end])
        ds=fits_sum(memoryview(raw)[start:end])
        if ('CHECKSUM' in h and actual!=0xffffffff) or ds!=int(h['DATASUM']) or h['ARCFILE']!=r['dp_id']+'.fits':
            raise IOError('FITS checksum '+str((src,actual,ds,h['DATASUM'],start,end,len(raw))))
        if h['ESO SEQ ARM']!='IRDIS' or h['ESO DPR TYPE']!=r['dp_type']:raise ValueError('Mode mismatch '+str(src))
        d=primary.data.reshape((-1,1024,2048))
        expected=1 if h['ESO DET FRAM TYPE']=='INT' and r['dp_type'] in ('SKY','FLAT,LAMP','OBJECT,FLUX') else h['ESO DET NDIT']
        if len(d)!=expected or abs(h['MJD-OBS']-float(r['mjd_obs']))>1e-6:raise ValueError('Dates or NDIT '+str(src))
        tile=np.stack([d[:,Y0:Y0+SIZE,X0+x:X0+x+SIZE] for x in (0,1024)],axis=1).astype('f4')
        hdr={k:h[k] for k in KEYS if k in h}
    if r['dp_type']=='FLAT,LAMP':
        # Calibrations only need a robust image per integration time.
        tile=np.nanmedian(tile,axis=0,keepdims=True)
    temp=target.with_suffix('.tmp.npy')
    np.save(temp,tile)
    temp.replace(target)
    info=dict(header=hdr,source=r['access_url'],bytes=src.stat().st_size,source_sha256=sha(src),
              crop_sha256=sha(target),shape=list(tile.shape),XY0=[X0,Y0],medians=np.nanmedian(tile,axis=(0,2,3)).tolist())
    meta.write_text(json.dumps(info,indent=2)+'\n')
    return r['dp_id'],list(tile.shape),np.round(info['medians'],2).tolist(),round(time.monotonic()-t,2)

def get(r):
    p,m=paths(r)
    info=json.loads(m.read_text())
    if info['XY0']!=[X0,Y0] or info['source']!=r['access_url']:raise ValueError(p)
    return info['header'],np.load(p,mmap_mode='r')

def inventory(nights):
    science=metadata()
    flats=flat_metadata()
    return list({r['dp_id']:r for night in nights for r in flats[night]+[r for r in science if r['exp_start'].startswith(night)]}.values())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nights',nargs='*')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--only',type=str,default='')
    parser.add_argument('--check',action='store_true')
    opt=parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    rows=[r for r in inventory(opt.nights or NIGHTS) if opt.only in r['dp_id']]
    ready=[r for r in rows if complete(r)]
    todo=[r for r in ready if not paths(r)[1].exists()]
    print('required, ready, new',len(rows),len(ready),len(todo),flush=True)
    if opt.check:
        if len(rows)!=len(ready) or todo:raise FileNotFoundError('missing inputs')
        for r in rows:
            p,m=paths(r); info=json.loads(m.read_text())
            assert info['source_sha256']==sha(rawfile(r)) and info['crop_sha256']==sha(p)
        print('All compressed sources and crops match their recorded checksums.')
        return
    if len(todo)==1 or opt.workers==1:
        for r in todo:print(*extract(r),flush=True)
    elif todo:
        with ProcessPoolExecutor(max_workers=opt.workers) as pool:
            for result in pool.map(extract,todo):print(*result,flush=True)

if __name__=='__main__':main()
