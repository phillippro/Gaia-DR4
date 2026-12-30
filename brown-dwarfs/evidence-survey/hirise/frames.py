"""Read public HiRISE frames one at a time. Preserve all three CRIRES detectors."""
from pathlib import Path
import gzip,subprocess,os,re,io,hashlib,sys,html,csv
from astropy.io import fits
import numpy as np
from scipy.ndimage import median_filter,gaussian_filter1d
from scipy.signal import find_peaks
D=Path(__file__).resolve().parent
R=Path(os.environ.get('BD_HI',D/'raw'))
def save(path,rows):
    with (D/path).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def frame(key):
    assert re.fullmatch(r'CRIRE\.[0-9:T.\-]+',key)
    path=R/(key+'.part')
    meta=(R/(key+'.hdr')).read_text()
    size=int(re.findall(r'Content-Length:\s*(\d+)',meta,re.I)[-1])
    assert path.stat().st_size==size
    # Unix compress (.Z) from the ESO raw data portal.
    with path.open('rb') as f:
        raw=subprocess.run(['gzip','-dc'],stdin=f,capture_output=True,check=True).stdout
    with fits.open(io.BytesIO(raw),memmap=False,checksum=True) as hdus:
        hdr=hdus[0].header
        assert hdr['INSTRUME']=='CRIRES'
        arr=np.stack([hdus['CHIP%d.INT1'%n].data for n in range(1,4)]).astype(np.float32)
        assert arr.shape==(3,2048,2048) and len(raw)%2880==0
        assert all(h.fileinfo()['datLoc']+h.fileinfo()['datSpan']<=len(raw) for h in hdus)
        return hdr,arr
def browse(key):
    hdr,v=frame(key);print(key,v.shape,hdr.get('ESO OBS NAME'),hdr.get('ESO DET SEQ1 DIT'),hdr.get('ESO INS MODE'),flush=True)
    print([k for k in hdr.keys() if ('HRI' in k or 'HIR' in k)][:15])
    for a in v:
        p=np.nanmedian(a[:,900:1110],axis=1);f=gaussian_filter1d(p-median_filter(p,size=41),.7)
        pk=find_peaks(f,distance=8)[0];ii=pk[f[pk].argsort()[-12:]]
        print('median',np.nanmedian(p),'profile',[(i,round(f[i],1)) for i in sorted(ii)],flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:browse(k)

