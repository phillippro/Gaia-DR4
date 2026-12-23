"""Check the static-background hypothesis for the 2022 NIRC2 source."""
from pathlib import Path
import io,csv,sys,hashlib
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from search import fetch,write

def tap(url,q,name,cache):
    raw=fetch(url,{'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},name,cache)
    return list(csv.DictReader(io.StringIO(raw.decode('utf8'))))

def main(cache):
    cache.mkdir(parents=True,exist_ok=True)
    rows=[]
    for table,key in [('gaiadr3','near3'),('gaiadr4','near4b')]:
        q=f"select source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag from {table}.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',215.62096,55.87090,0.003))"
        x=tap('https://gea.esac.esa.int/tap-server/tap/sync',q,key,cache)
        assert x and x[0]['source_id']=='1610409365004719488'
        rows.append(dict(archive=table,count=len(x),radius_as=10.8,first_id=x[0]['source_id'],query=q))
    q="select top 100 * from fp_psc where contains(point('ICRS',ra,dec),circle('ICRS',215.62096,55.87090,0.0055))=1"
    x=tap('https://irsa.ipac.caltech.edu/TAP/sync',q,'irsa',cache)
    star=next(r for r in x if r['designation']=='14222954+5552123')
    rows.append(dict(archive='2MASS_PSC',count=len(x),radius_as=19.8,first_id=star['designation'],query=q))
    write('neighbours.csv',rows)
    # Position only for evaluation of an old ~3 arcsec PSF. Neglect parallax and orbital terms.
    with open('../../parent.csv') as f:
        primary=next(r for r in csv.DictReader(f) if r['hip']=='70253')
    ident=primary['source_id']
    dec=float(primary['dec'])
    theta=np.radians(174.72)
    ra_b=float(primary['ra'])+((2022.117-2017.5)*float(primary['pmra'])+747.67*np.sin(theta))/3600000/np.cos(np.radians(dec))
    de_b=dec+((2022.117-2017.5)*float(primary['pmdec'])+747.67*np.cos(theta))/3600000
    coords=[[float(star['ra']),float(star['dec'])],[ra_b,de_b]]
    out=[]
    for b in 'jhk':
        name=b+'i1100185.fits'
        url='https://irsa.ipac.caltech.edu/cgi-bin/2MASS/IM/nph-im?ds=asky&atdir=/ti03&dh=990314n&scan=110&name='+name
        data=fetch(url,None,name,cache)
        a,h=fits.getdata(io.BytesIO(data),header=True)
        (x,y),(xb,yb)=WCS(h).all_world2pix(coords,0)
        radius=np.hypot(xb-x,yb-y)
        phi=np.arctan2(yb-y,xb-x)
        ang=np.arange(360)*np.pi/180+phi
        # Robust, descriptive comparison with the PSF wing at the same separation.
        ring=map_coordinates(a,[y+radius*np.sin(ang),x+radius*np.cos(ang)],order=1)
        ref=ring[35:-35]
        std=1.4826*np.median(abs(ref-np.median(ref)))
        ix,iy=round(xb),round(yb)
        cut=a[iy-1:iy+2,ix-1:ix+2]
        v=dict(band=b,designation=star['designation'],xdate=star['xdate'],mag=star[b+'_m'],mag_err=star[b+'_msigcom'],
               ra_deg=ra_b,de_deg=de_b,dist_pixels=radius,pixel_scale_as=1.0,sample=ring[0],ring_median=np.median(ref),ring_scaled_mad=std,
               residual_in_scaled_mad=(ring[0]-np.median(ref))/std,local_peak=bool(cut[1,1]==cut.max()),image=url,sha256=hashlib.sha256(data).hexdigest())
        out.append(v);print(v)
    write('background.csv',out)
if __name__=='__main__':main(Path(sys.argv[1] if len(sys.argv)>1 else 'cache'))
