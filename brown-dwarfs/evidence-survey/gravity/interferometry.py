"""Check phase referencing in the public ESO DUAL_SCI_VIS data.
Read just the complete science OIFITS extensions, skip acquisition images. 
Use the calibration named by the ESO headers and the sign and dispersion convention of gravity 1.9.7.
"""
from pathlib import Path
import os,sys,csv,io,warnings,hashlib
import numpy as np
from scipy.optimize import minimize,least_squares
from astropy.io import fits
from astropy.utils.exceptions import AstropyUserWarning
from functools import lru_cache
D=Path(__file__).resolve().parent
ROOT=D.parent
FILES=Path(os.environ.get('BD_OIFITS',D/'archive'))
CAL=D/'GRAVI_DISP_MODEL_2019-10-17.fits'
with (D/'eso_gravity_products.csv').open() as f:
    ID=list(csv.DictReader(f))
model=fits.getdata(CAL,'DISP_MODEL')
CHECK=fits.getheader(CAL)['DATAMD5']
FAC=np.pi/180/3600000
def pol(c,x):
    return np.polynomial.polynomial.polyval(x,c)
def reconstruct(flux,lam):
    # Use the delivered per-beam average voltages and path lengths. This is an approximation to
    # the per-DIT calculation used in the pipeline prior to time averaging.
    out=[]
    for j in range(len(flux)):
        row=model[j%4]
        w=row['WAVE0']/lam-1.
        path=flux['OPD_MET_FC'][j]
        stretch=.5e-6*sum(pol(row['LIN_FDDL_'+ins],flux[ins+'_POS'][j]) for ins in ['SC','FT'])
        out.append(path*pol(row['N_MEAN'],w)+stretch*pol(row['N_DIFF'],w))
    return np.array(out)

@lru_cache(maxsize=200)
def readfile(i,ext=10):
    p=FILES/(str(i)+'.fits')
    cache=Path(os.environ.get('BD_FITSCACHE',FILES/'cache'))
    cache.mkdir(exist_ok=True)
    target=cache/('%s_%s.npz'%(i,ext))
    if os.environ.get('BD_IGNORE_CACHE')!='1' and target.is_file() and target.stat().st_mtime>p.stat().st_mtime:
        with np.load(target,allow_pickle=False) as z:
            d={k:z[k] for k in z.files}
        return {k:(v.item() if v.ndim==0 else v) for k,v in d.items()}
    # Ignore only truncated trailing ACQ images. Read and check the full OI_VIS, OI_FLUX and wavelength tables.
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='File may have been truncated.*')
        h=fits.open(p,memmap=False)
        z=h[0].header
        assert z['ESO PRO CATG']=='DUAL_SCI_VIS'
        assert abs(float(ID[i]['t_min'])-z['MJD-OBS'])<.0003
        keys=[k.replace('CATG','DATAMD5') for k,t in z.items() if 'CAL' in k and t=='DISP_MODEL']
        assert CHECK in [z[k] for k in keys],(i,keys)
        x,y=z['ESO INS SOBJ X'],z['ESO INS SOBJ Y']
        for key in [('OI_VIS',ext),('OI_FLUX',ext),('OI_WAVELENGTH',ext)]:
            info=h[key].fileinfo()
            assert info['datLoc']+info['datSpan']<=p.stat().st_size,(key,i)
        vis=h['OI_VIS',ext].data;flux=h['OI_FLUX',ext].data
        l=h['OI_WAVELENGTH',ext].data['EFF_WAVE'].astype(float)
        # Absolute reference is not carried by VISPHI for all files. Always work with coherent VISDATA.
        u=vis['UCOORD'].copy();v=vis['VCOORD'].copy()
        U=u[:,None]*(2*np.pi*FAC)/l
        V=v[:,None]*(2*np.pi*FAC)/l
        order=vis['STA_INDEX']
        ar=flux['STA_INDEX'].reshape(-1,4)
        ii=[];jj=[]
        for b,(left,right) in enumerate(order):
            a=b//6
            ii.append(a*4+list(ar[a]).index(left));jj.append(a*4+list(ar[a]).index(right))
        # Pipeline means may use different accepted integration sets in OI_FLUX and OI_VIS.
        # This is a baseline-order guard. No off-axis MET measurement is re-applied.
        usable=(~vis['FLAG']).any(axis=1)
        met_delta=np.max(np.abs(flux['OPD_MET_FC'][ii]-flux['OPD_MET_FC'][jj]-vis['OPD_MET_FC'])[usable])
        assert met_delta < (1.e-7 if np.hypot(x,y)<.001 else 2.e-6),met_delta
        data=vis['VISDATA'].copy()
        if np.hypot(x,y)<.001:
            opd=reconstruct(flux,l)
            data*=np.exp(-2j*np.pi*(opd[ii]-opd[jj])/l)
        else:
            data*=np.exp(-1j*(U*x+V*y))
        err=abs(vis['VISERR'].copy())
        flag=vis['FLAG'].copy()|~np.isfinite(data)|(err<=0)|~np.isfinite(err)
        obj=dict(l=l,U=U,V=V,u=u,v=v,x=x,y=y,err=err,data=data,flag=flag,
          t=vis['MJD'].copy(),n=len(u),i=i,dit=z['ESO DET2 SEQ1 DIT'],nexp=z['ESO DET2 NDIT'],date=z['DATE-OBS'],
          tel=z['ESO ISS CONF T1NAME'],cat=z['ESO PRO CATG'],st=order.copy(),raw=vis['VISDATA'].copy())
        h.close()
    np.savez(target,**obj)
    return obj

def paired(i,refs,ext=10):
    off=readfile(i,ext)
    cal=[readfile(q,ext) for q in refs]
    assert all(np.array_equal(c['st'][:6],off['st'][:6]) for c in cal)
    # Combine the phase of the on-axis star in each channel, preserving per-baseline spectral structure.
    d=np.concatenate([np.where(c['flag'],0.,c['data']).reshape(-1,6,len(c['l']))/(c['nexp']*c['dit']) for c in cal])
    nvalid=np.concatenate([(~c['flag']).reshape(-1,6,len(c['l'])) for c in cal]).sum(axis=0)
    mean=d.sum(axis=0)/np.maximum(nvalid,1)
    mean=np.where((nvalid>0)&(abs(mean)>0),mean,np.nan)
    k=np.arange(off['n'])%6
    # Channels without valid reference flux are excluded from the astrometry.
    with np.errstate(divide='ignore',invalid='ignore'):
        ratio=off['data']/mean[k]/(off['nexp']*off['dit'])
        sig=off['err']/abs(mean[k])/(off['nexp']*off['dit'])
    return off,ratio,sig
def brief(i,ref,x,y,ext=10):
    off,rat,err=paired(i,ref,ext)
    l=off['l']
    w=~off['flag']&(l>2.04e-6)&(l<2.405e-6)
    k=2*np.pi/l
    phase=(off['U']*x+off['V']*y)
    v=np.exp(1j*phase)
    raw=np.nan_to_num(rat/err)*w
    med=np.sqrt(w.sum(axis=1))
    sig=(raw*v).sum(1)/med
    lags=np.arange(-60.,60.,.4)
    vals=np.exp(1j*np.outer(lags*1.e-6,k))@(raw*v).T
    e=abs(vals)
    print(i,'S',off['x'],off['y'],'snr',np.round(abs(sig[:6]),1),'phi',np.angle(sig[:6]).round(2))
    print('  rel_delay',lags[e.argmax(0)][:6].round(1),'peak',(e.max(0)/med)[:6].round(1),'star',(abs(raw.sum(1))/med)[:6].round(1))
if __name__=='__main__':
    for n,refs,x,y in [(7,[6,8],155.95,96.41),(9,[8,10],155.95,96.41),(22,[21,23],159.67,37.78),(27,[26,28],-275.045,-431.989),(36,[35,37],-275.045,-431.989),(115,[114,116],-303.32,-384.159),(79,[78,83],168.99,202.521),(54,[53,55],-368.523,686.03),(45,[44,46],-699.876,112.491),(94,[93,95],141.5,-26.)]:
        try:brief(n,refs,x,y)
        except Exception as e:print(n,'EXCEPTION',repr(e)[:280])

