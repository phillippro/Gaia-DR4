"""NIRC2 calibration maps. Use the versions linked from the authors' wiki."""
from ao_get import *
import re,zipfile
import numpy as np
from functools import lru_cache
from astropy.io import fits
from scipy.ndimage import map_coordinates
SOURCE='https://codeload.github.com/jluastro/nirc2_distortion/zip/'
COMMIT='e2360151c728cce5041af9d8f5ecb9694b7b6e34'
def install(root):
    source=root/'nirc2distortion.zip'
    if not source.exists():subprocess.run(['curl','-fLsS','--retry','2',SOURCE+COMMIT,'-o',str(source)],check=True)
    index=[]
    with zipfile.ZipFile(source)as z:
        assert z.comment.decode()==COMMIT
        for n in sorted(z.namelist()):
            f=Path(n).name
            if not re.fullmatch('nirc2_distort_[XY](err_resid)?_(pre|post)20150413_v[12].fits',f):continue
            x=z.read(n);p=root/f
            if p.is_file():assert p.read_bytes()==x
            else:p.write_bytes(x)
            h=hashlib.sha1(b'blob '+str(len(x)).encode()+b'\0'+x).hexdigest()
            if f=='nirc2_distort_X_post20150413_v1.fits':assert h=='1a1dd98b824a92fa9a70c082ccf1218f6542b610'
            v=fits.getdata(p)
            assert v.shape==(1024,1024)and np.isfinite(v).all()
            index.append(dict(file=f,url='https://raw.githubusercontent.com/jluastro/nirc2_distortion/'+COMMIT+'/'+f,
                bytes=len(x),sha256=sha(p),blob=h,lo=v.min(),hi=v.max()))
    assert len(index)==12
    if (A/'maps.csv').is_file():
        for q,r in zip(rd(A/'maps.csv'),index):assert q['sha256']==r['sha256']
    else:save(A/'maps.csv',index)
    print('maps',len(index))
@lru_cache(12)
def grid(root,axis,period,version):
    return fits.getdata(root/f'nirc2_distort_{axis}_{period}20150413_v{version}.fits').astype(float)
def location(root,h,z,mode='sky',refract=True):
    # z in raw zero-based pixels (2,n). On subarrays use a nominal
    # centered cut. This assumption is tested separately from the fit.
    x,y=z[0]+(1024-int(h['nx']))*.5,z[1]+(1024-int(h['ny']))*.5
    pre=h['date']<'2015-04-13'
    pa0=float(h['pa']);pa=pa0;px=float(h['px'])
    if mode=='header':pa=float(h['pa_koa'])
    if mode!='raw' and h['cam']=='narrow':
        tag='pre'if pre else 'post'
        def value(ax):return map_coordinates(grid(root,ax,tag,2 if mode=='other'and pre else 1),[y,x],order=1,mode='nearest')
        a,b=value('X'),value('Y')
        fac=-1. if mode=='flip' else 1.
        x=x+fac*a;y=y+fac*b
    c,s=np.cos(np.radians(pa)),np.sin(np.radians(pa))
    out=px*np.array([[-c,s],[s,c]])@np.vstack((x,y))
    if refract:
        # First-order achromatic differential refraction at Keck.
        # Apply both tangential and radial scale changes. No colour DCR.
        el=np.radians(float(h['el']));a=np.radians(float(h['parang']))
        zen=np.array([np.sin(a),np.cos(a)])
        out=(np.eye(2)+.000175*(np.eye(2)+np.outer(zen,zen)/np.tan(el)**2))@out
    return out
if __name__=='__main__':install(Path(sys.argv[1]))
