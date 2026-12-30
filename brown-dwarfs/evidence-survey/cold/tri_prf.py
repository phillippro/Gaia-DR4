"""Fetch separately from the MAST reference grid. Interpolate detectors once."""
from select_list import *
import numpy as np,hashlib
from astropy.io import fits
from itertools import product
root='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/'
LOC={9:(2,3,757,361),36:(2,3,1840,314),63:(2,4,315,36),90:(2,4,745,42),100:(1,2,333,70)}
def enclosing(x,p):
    i=np.searchsorted(p,x)
    assert 0<i<len(p)
    w=(x-p[i-1])/(p[i]-p[i-1])
    return [(p[i-1],1.-w),(p[i],w)]
def main():
    F=P/'trio';R=D/'field'/'tessprf'
    save0={};listing=[]
    for a in rd(F/'times.csv'):
        if a['key']!='w14':continue
        seg=int(a['seg']);cam,ccd,x,y=LOC[seg]
        x+=float(a['xA']);y+=float(a['yA'])
        value=np.zeros((117,117));tot=0.
        for (c,wx),(r,wy) in product(enclosing(x,[45,557,1069,1580,2092]),enclosing(y,[1,513,1025,1537,2048])):
            p=R/f'tess2019107181901-prf-{cam}-{ccd}-row{r:04d}-col{c:04d}.fits'
            assert p.stat().st_size==230400
            with fits.open(p) as hd:
                h=hd[0].header
                assert all(h[k]==v for k,v in zip(('CAM','CCD','CCD_CREF','CCD_RREF','NSAMP','CRPIX1P','CRPIX2P'),(cam,ccd,c,r,9,59,59)))
                assert h['VERSION']=='UPDATED_2.0'
                image=hd[0].data
                assert image.shape==(117,117)and np.isfinite(image).all()and 78.<image.sum()<84.,(p,image.sum())
                value+=wx*wy*image;tot+=wx*wy
            listing.append(dict(seg=seg,x=x,y=y,coef=wx*wy,file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),uri=root+f'cam{cam}_ccd{ccd}/'+p.name))
        assert abs(tot-1.)<1.e-10
        save0[str(seg)]=value
        v=value.reshape(13,9,13,9).sum((0,2))
        print(seg,value.sum(),np.min(v),np.max(v),np.unravel_index(value.argmax(),value.shape))
    assert len({r['file']for r in listing})==18
    save(F/'prf.csv',listing)
    np.savez_compressed(F/'prfs.npz',**save0)
if __name__=='__main__':main()
