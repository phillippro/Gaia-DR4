"""Build compact template grids for diagnostics, independent of the target velocity.
Input ESO SkyCalc optical depths and the H1567 wavelength initializer are from
the adjacent public-archive spectral reduction. Hash these inputs. SVO states
air wavelengths for BT-Settl-CIFIST. Include a data-based wavelength check.
"""
import numpy as np,sys,csv,hashlib,os
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
D=Path(__file__).resolve().parent
R=Path(os.environ.get('BD_HI',D/'raw'))
S=D.parent/'spectral';C=299792.458
U=Path(os.environ.get('BD_COMPANION_SOURCE',D.parent.parent/'companion-data'))
sys.path.insert(0,str(S))
from disjoint import load,prepare,template
def save(name,r):
    with (D/name).open('w') as f:
        wr=csv.DictWriter(f,list(dict.fromkeys(k for q in r for k in q)));wr.writeheader();wr.writerows(r)
def saveref(path,tag,url=''):
    return dict(resource=tag,file=path.name,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source=url)
def run():
    d,meta,y=load()
    src=[saveref(Path(os.environ.get('BD_FIRST_PASS',U/'scratch'/'calibrated.npy')),'H1567 calibration')]
    # Masked spectra of a different object for sensitivity and frame validation.
    # Store a robust empirical stack on each of the 21 detector-order segments.
    data={}
    CD=[]
    for h in range(21):
        ab=[prepare(a,z['bary'],.9) for a,z in zip(y[:,h],d) if z['snr']>=6.]
        grid,b,n=template([q for q in ab if q])
        CD.append(np.stack([grid,b(grid),n]))
    data['empirical']=np.stack(CD)
    wave=np.array([np.median(v[v[:,0]>0],axis=0) for v in y[:,:,0].transpose(1,0,2)])
    assert wave.shape==(21,2048) and np.all(np.diff(wave,axis=1)>0)
    data['wave0']=wave
    for wet in ['wet','dry']:
        file=U/'raw'/('sky_'+wet+'.fits')
        src.append(saveref(file,'SkyCalc '+wet,'https://www.eso.org/observing/etc/bin/gen/form?INS.MODE=swspectr+INS.NAME=SKYCALC'))
        a=fits.getdata(file,1)
        x=a['lam'].astype(float)
        assert x.min()<1468 and x.max()>1780,(x.min(),x.max())
        cut=(x>1466)&(x<1782.)
        data['skyx']=C*np.log(x[cut])
        data[wet]=(-np.log(np.clip(a['trans'][cut],1.e-6,1.))).astype(np.float32)
        print('sky',wet,len(data[wet]),np.median(np.diff(data['skyx'])),flush=True)
    for fid,name in [(34,'1600'),(53,'1800'),(12,'1300')]:
        path=R.parent/('bt%d.dat'%fid)
        url='https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=bt-settl-cifist&fid=%d&format=ascii'%fid
        src.append(saveref(path,'BT-Settl '+name,url))
        with open(path) as f:
            head=[next(f) for i in range(8)]
            assert 'teff = '+name+' K' in head[1] and 'ANGSTROM' in head[6]
        x,v=np.loadtxt(path,comments='#',unpack=True)
        assert len(v)>1150000 and x.max()>20000
        ok=(x>14550)&(x<17920)
        w=x[ok]/10.;f=v[ok]
        w,i=np.unique(w,return_index=True);f=f[i]
        s=(1000./w)**2
        n=1.+1.e-8*(8342.13+2406030./(130.-s)+15997./(38.9-s))
        z=C*np.log(w*n)
        grid=np.arange(z[0],z[-1],.55)
        spec=np.interp(grid,z,f)
        # Divide out smooth shape. Pixel and line broadening are applied later.
        data['bt'+name]=np.stack([grid,spec/gaussian_filter1d(spec,150)-1.])
        print(name,len(w),np.median(np.diff(z)),np.max(np.diff(z)),flush=True)
    np.savez_compressed(D/'reference.npz',**data)
    save('reference.csv',src)
if __name__=='__main__':run()

