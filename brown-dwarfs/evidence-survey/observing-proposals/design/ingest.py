"""Optional import from raw services. Offline replay uses fixed inputs in input/."""
import gzip,sys,re,json
import numpy as np
from common import *

def load_spectral(filedir):
    p=filedir/'bt1800.vot'
    assert sig(p)=='5eb01dcf38dd6414af42d67386c7faebbfafa8be3dd50a3e87648d8ae42afdd1'
    x=np.asarray(re.findall(br'<TD>((?:1[4-9]|2[0-5])[0-9]{3}\.[0-9]+)</TD><TD>([^<]+)</TD>',p.read_bytes()),float)
    x[:,0]*=0.1
    assert x.shape[0]>150000 and (np.diff(x[:,0])>0).all() and (x[:,1]>0).all()
    # Save only spectra smoothed to the instrumental resolution and rotation,
    # on a uniform log-wavelength grid. Preserve the exact 64-bit samples.
    from scipy.interpolate import CubicSpline
    from scipy.ndimage import gaussian_filter1d
    C=299792.458
    dv=.4
    args=C*np.log(x[:,0])
    v=np.arange(args.min()+1.,args.max()-1.,dv)
    y=CubicSpline(args,x[:,1])(v)
    data={}
    for vs in [9.6,15.]:
        mu=.6
        t=dv*np.arange(-45,46)/vs
        b=np.maximum(0.,1.-t*t)
        L=2*(1.-mu)*np.sqrt(b)+.5*np.pi*mu*b
        z=gaussian_filter1d(np.convolve(y,L/L.sum(),'same'),C/(86000*2.35482*dv))
        data[str(vs)]=z
    np.savez_compressed(I/'broadened.npz',v=v,**data)
def stellar_models():
    from scipy.interpolate import CubicSpline
    with np.load(I/'broadened.npz',allow_pickle=False)as data:
        return {vs:CubicSpline(data['v'],data[str(vs)])for vs in [9.6,15.]}
def response(block,interp):
    arg=299792.458*np.log(np.array(block['wavelength'])*1e9)
    # Independent alignment trials include systemic velocity and BERV.
    cols=[]
    for rv in np.arange(-30.,30.1,3.):
        w=arg-rv
        f=interp(w)
        den=np.nanpercentile(f,90.)
        cols.append(np.array([f/den,interp(w,1)/den,interp(w,2)/den,interp(w,3)/den]))
    return np.array(cols,dtype=np.float32)
def channels():
    for p in sorted(I.glob('ETC_*.json.gz')):
        obj=json.loads(gzip.decompress(p.read_bytes()))
        for block in obj['data']['plots']['spectra']:
            yield obj['input']['target']['brightness']['magband'],block
def ingest_etc(filedir):
    rows=[]
    for name,tag in [('pairHlim','H')]+[('pair%d'%n,'K%d'%n)for n in [23,24,25,26,27,28]]:
        p=filedir/(name+'.response')
        q=json.loads(p.read_bytes())
        a=json.loads((filedir/(name+'.json')).read_bytes())
        assert a['timesnr']['DET1.DIT']==300 and a['sky']['airmass']==1.5
        (I/('request_'+tag+'.json')).write_text(json.dumps(a,indent=2)+'\n')
        rows.append(dict(tag=tag,endpoint='https://etc.eso.org/api/Crires/',returned=sig(p),success=q['success'],message=q.get('error','')))
        if not q['success']:continue
        for field in ('instrument','sky','seeing','timesnr','target'):
            assert q['input'][field]==a[field],(field,q['input'][field])
        (I/('ETC_'+tag+'.json.gz')).write_bytes(gzip.compress(p.read_bytes(),mtime=0))
    save(I/'etc_receipts.csv',rows)
def fits_note(filedir):
    from astropy.io import fits
    fields=['MJD-OBS','PROG_ID','OBJECT','SPEC_RES','SNR','EXPTIME','HIERARCH ESO INS SLIT1 NAME']
    data=[]
    for band,uid in [('H','ADP.2025-11-25T12:42:27.268'),('K','ADP.2026-10-05T14:37:30.531')]:
        path=filedir/('cd'+band+'.fits')
        with fits.open(path)as f:
            h=f[0].header
            a=f[1].data
            ok=(a['QUAL'][0]==0)&(a['ERR'][0]>0)
            data.append(dict(idp=uid,band=band,sha256=sig(path),**{k:h.get(k)for k in fields},
                             median_flux=fmt(np.nanmedian(a['FLUX'][0][ok])),med_snr=fmt(np.nanmedian(a['FLUX'][0][ok]/a['ERR'][0][ok]))))
    save(I/'idp_check.csv',data)
if __name__=='__main__':
    folder=Path(sys.argv[1])
    ingest_etc(folder)
    fits_note(folder)
    load_spectral(folder)
