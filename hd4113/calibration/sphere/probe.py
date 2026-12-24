import archive as a
import subprocess,io
from astropy.io import fits
import numpy as np
from scipy.ndimage import gaussian_filter,maximum_filter,median_filter
def read(r):
    b=subprocess.check_output(['gzip','-dc'],stdin=a.rawfile(r).open('rb'))
    h=fits.open(io.BytesIO(b))
    return h[0].header,np.atleast_3d(h[0].data) if h[0].data.ndim==3 else h[0].data[None,...]
def inspect(night):
    for type in ['SKY','OBJECT,CENTER','OBJECT','OBJECT,FLUX']:
        rows=[r for r in a.metadata() if r['exp_start'].startswith(night) and r['dp_type']==type]
        if not rows or not a.complete(rows[0]):continue
        h,z=read(rows[0])
        print(type,z.shape,h.get('ESO TEL PARANG START'),h.get('ESO TEL PARANG END'),h.get('ESO INS1 DITH POSX'),h.get('ESO INS1 DITH POSY'),h.get('ESO INS4 FILT2 NAME'),h.get('ESO OCS WAFFLE ORIENT'),h.get('ESO DET FRAM UTC'))
        for ch in range(2):
            img=np.nanmedian(z[:,395:640,1024*ch+355:1024*ch+601],axis=0)
            im=median_filter(img,3)
            sm=gaussian_filter(im,.8)-gaussian_filter(im,5)
            print(ch,np.round(np.nanpercentile(img,[1,50,99,99.98,100]),2))
            y,x=np.where(sm==maximum_filter(sm,7))
            top=np.argsort(sm[y,x])[::-1][:14]
            print(' '.join('%d,%d:%d'%(x[j]+355,y[j]+395,sm[y[j],x[j]]) for j in top))
if __name__=='__main__':
    import sys
    inspect(sys.argv[1])
