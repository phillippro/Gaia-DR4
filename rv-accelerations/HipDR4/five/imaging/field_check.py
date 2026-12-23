"""Empirical 2MASS fixed-background test. No claim of formal detection completeness."""
from pathlib import Path
import csv, io, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from search import fetch, write

def main(cache):
    query={'-source':'II/246/out','-c':'215.62096 +55.87090','-c.rs':300,
           '-out':'2MASS,RAJ2000,DEJ2000,Jmag,Hmag,Kmag,Qflg','Kmag':'<13'}
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
    catalogue=fetch(url,query,'fieldvis',cache).decode()
    controls=[]
    for line in catalogue.splitlines():
        v=line.split()
        if len(v)==7 and v[-1]=='AAA' and 11<float(v[5])<13:
            controls.append((v[0],*map(float,v[1:6])))
    assert len(controls)==3
    with open('background.csv') as f:
        rows=list(csv.DictReader(f))
    psc=list(csv.DictReader(io.StringIO((cache/'irsa').read_text())))
    star=next(x for x in psc if x['designation']=='14222954+5552123')
    out=[]
    for n,record in enumerate(rows):
        b=record['band']
        a,h=fits.getdata(cache/(b+'i1100185.fits'),header=True)
        wcs=WCS(h)
        (x,y),(xb,yb)=wcs.all_world2pix([[float(star['ra']),float(star['dec'])],
              [float(record['ra_deg']),float(record['de_deg'])]],0)
        # Subpixel interpolation twice, first to relocate the control template into
        # the primary's wing and then to measure the hypothesized central signal.
        u,v=np.meshgrid(np.arange(-6,8),np.arange(-6,8))
        r=float(record['dist_pixels'])
        phi=np.arctan2(yb-y,xb-x)
        ang=phi+np.radians([0,*range(40,321,15)])
        X,Y=x+r*np.cos(ang),y+r*np.sin(ang)
        for control in controls:
            name,ra,de,*mags=control
            sx,sy=wcs.all_world2pix([[ra,de]],0)[0]
            response=[]
            for tx,ty in zip(X,Y):
                dx,dy=u-tx%1,v-ty%1
                template=map_coordinates(a,[sy+dy,sx+dx],order=1)
                template-=np.median(template[(np.hypot(dx,dy)>5)&(np.hypot(dx,dy)<=6)])
                peak=map_coordinates(template,[[6+ty%1],[6+tx%1]],order=1)[0]
                response.append(peak*10**(.4*(mags[n]-12)))
            scale=float(record['ring_scaled_mad'])
            obs=map_coordinates(a,[Y,X],order=1)-float(record['ring_median'])
            for mag in [12,12.5,13,13.5,14]:
                s=np.array(response)*10**(-.4*(mag-12))/scale
                passed=(s+obs/scale)>5
                out.append(dict(band=b,control=name,control_mag=mags[n],trial_mag=mag,
                    predicted_peak_scaled_mad=s[0],fixed_site_pass=passed[0],
                    n_angles=len(ang)-1,above_threshold=int(sum(passed[1:]))))
    write('field_check.csv',out)
    for b in 'jhk':
        for m in [12,12.5,13,13.5,14]:
            q=[v for v in out if v['band']==b and v['trial_mag']==m]
            print(b,m,[round(v['predicted_peak_scaled_mad'],1) for v in q],sum(v['above_threshold'] for v in q),sum(v['n_angles'] for v in q))

if __name__=='__main__':main(Path(sys.argv[1] if len(sys.argv)>1 else 'cache'))
