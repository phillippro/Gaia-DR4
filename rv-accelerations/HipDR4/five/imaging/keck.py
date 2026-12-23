"""Download 11 NIRC2 and two OSIRIS products. Reproduce the L' candidate diagnostic."""
from pathlib import Path
import csv,sys,hashlib,io,os
from concurrent.futures import ThreadPoolExecutor
from search import KOA,fetch,write
import numpy as np
from scipy.ndimage import gaussian_filter, median_filter,map_coordinates
from scipy.optimize import least_squares
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SCALE=9.971 # mas/pixel, Service et al. 2016, post-2015 narrow camera
def archive(cache):
    raw=[]
    for table,hip in [('nirc2',70253),('osiris',62350)]:
        with open(f'footprint_Keck_{table}_{hip}.csv') as f:
            ids=sorted(row['koaid'] for row in csv.DictReader(f))
        where=' OR '.join(f"koaid='{k}'" for k in ids)
        q={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':f'select * from koa_{table} where '+where}
        data=fetch(KOA,q,'full_'+str(hip),cache)
        rows=list(csv.DictReader(io.StringIO(data.decode())))
        assert sorted(r['koaid'] for r in rows)==ids
        raw.extend(rows)
    def download(row):
        key=row['koaid']
        data=fetch('https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA',{'filehand':row['filehand']},key,cache)
        assert data.startswith(b'SIMPLE')
        h=fits.getheader(cache/key)
        return dict(koaid=key,semid=row['semid'],target=row['targname'],filter=row['filter'],
                    mask=h.get('SLITNAME',''),shape=str((h['NAXIS1'],h['NAXIS2'])),seconds=row['elaptime'],
                    sha256=hashlib.sha256(data).hexdigest())
    with ThreadPoolExecutor(3) as pool: result=sorted(pool.map(download,raw),key=lambda r:r['koaid'])
    write('keck_frames.csv',result)
    return [cache/r['koaid'] for r in result if r['koaid'].startswith('N2.')]

def fit(a,x0,y0,w=14,broad=False):
    cut=a[y0-w:y0+w+1,x0-w:x0+w+1]
    y,x=np.indices(cut.shape)-w
    def model(p):
        return (p[0]*np.exp(-.5*((x-p[1])**2+(y-p[2])**2)/p[3]**2)+p[4]+p[5]*x+p[6]*y-cut).ravel()
    bg=np.median(cut)
    p=least_squares(model,[np.max(gaussian_filter(cut,1))-bg,0,0,10 if broad else 4,bg,0,0],
        loss='soft_l1',f_scale=max(15,np.std(cut[:2,:])),
        bounds=([0,-8,-8,2,-np.inf,-np.inf,-np.inf],[np.inf,8,8,22 if broad else 8,np.inf,np.inf,np.inf])).x
    return np.array([p[0],x0+p[1],y0+p[2],2.355*p[3],p[4],np.std(model(p))])

def aperture(a,x,y,rad=5):
    dx,dy=np.indices((29,29))-14
    d=np.hypot(dx,dy)
    cut=map_coordinates(a,[y+dy,x+dx],order=1)
    return np.sum(cut[d<=rad]-np.median(cut[(d>=10)&(d<14)]))

def run(cache):
    files=archive(cache)
    imgs=[fits.getdata(f).astype(float) for f in files]
    psf=imgs[1]-imgs[0] # short off-axis star minus matched blank
    primary=fit(psf,106,30)
    sky=imgs[2] # 27 s thermal sky, star dithered away
    _,xc,yc,*_=fit(sky,285,242,21,True)
    flux0=aperture(psf,*primary[1:3])/.8
    print('vortex centre',xc,yc,'off-axis reference',primary,flush=True)
    records=[];frames=[]
    for i in range(3,11):
        h=fits.getheader(files[i]);sec=h['ITIME']*h['COADDS']
        a=imgs[i]-(sec/27)*sky
        amp,x,y,width,bg,rms=fit(a,292,317)
        flux=aperture(a,x,y)/sec
        dx,dy=x-xc,y-yc
        # CD orientation only. Override nominal 9.952 mas scale with updated 9.971.
        de,dn=np.array([[h[f'CD{k}_{m}'] for m in (1,2)] for k in (1,2)],dtype=float)@[dx,dy]
        pa=float(np.degrees(np.arctan2(de,dn))%360)
        rho=float(np.hypot(dx,dy)*SCALE)
        rec=dict(koaid=files[i].name,seconds=sec,parang_deg=h['PARANG'],x_px=x,y_px=y,
                 center_x_px=xc,center_y_px=yc,rho_mas=rho,pa_deg=pa,
                 fwhm_px=width,aperture_dmag=-2.5*np.log10(flux/flux0),
                 peak_dmag=-2.5*np.log10(amp/sec/primary[0]*.8),peak_over_local_rms=amp/rms)
        records.append(rec)
        if sec>20:frames.append(a)
    write('nirc2_measurements.csv',records)
    print('five science frames',flush=True)
    for k in ['rho_mas','pa_deg','aperture_dmag','peak_dmag','peak_over_local_rms','fwhm_px']:
        v=[r[k] for r in records[-5:]]
        print(k, np.mean(v), np.std(v,ddof=1),flush=True)
    # Local, uncorrected aperture noise, no throughput or small-sample/FAP calibration.
    coadd=np.median(frames,axis=0)
    theta=np.arange(0,2*np.pi,2*np.pi/120)
    vals=[]
    for r in [16,20,25,30,35,40,50,60,70,75,80,90,100,120,150,180]:
        pts=[(xc+r*np.sin(t),yc+r*np.cos(t)) for t in theta]
        ap=np.array([aperture(coadd,x,y)/27 for x,y in pts if np.hypot(x-292,y-317)>18])
        mad=np.median(np.abs(ap-np.median(ap)))
        vals.append(dict(rho_mas=SCALE*r,apertures=len(ap),raw_5mad_sigma_dmag=-2.5*np.log10(5*1.4826*mad/flux0)))
    write('nirc2_noise.csv',vals)
    # Detector cutout and sky-subtracted frame preview. No derotation or ADI self-subtraction.
    a=gaussian_filter(median_filter(coadd,3),1.4)
    crop=a[201:355,210:364]
    fits.writeto('nirc2_preview.fits',crop.astype('f4'),overwrite=True)
    fig,ax=plt.subplots(figsize=(4.9,4.65))
    ax.imshow(np.arcsinh(crop/240),cmap='magma',origin='lower',vmin=-1,vmax=5.4,interpolation='nearest')
    x=np.mean([r['x_px'] for r in records[-5:]])-210
    y=np.mean([r['y_px'] for r in records[-5:]])-201
    ax.add_patch(plt.Circle((x,y),10,facecolor='none',edgecolor='#80e2ea',lw=1.2))
    ax.plot(xc-210,yc-201,'+',color='white',ms=10,mew=1.25)
    ax.annotate('Point source',xy=(x+10,y),xytext=(x+16,y+8),color='white',size=9)
    ax.text(xc-210+13,yc-201-3,'Vortex centre',fontsize=8,color='white')
    for (u,v,s) in [(0,-16,'N'),(16,0,'E')]:
        ax.arrow(15,135,u,v,color='white',head_width=2.3,head_length=2.3,length_includes_head=True)
        ax.text(15+1.34*u,135+1.34*v,s,ha='center',va='center',color='white',fontsize=8)
    ax.plot([9,9+500/SCALE],[9,9],color='white',lw=1.65)
    ax.text(9,13,'0.5 arcsec',color='white',size=8)
    ax.axis('off')
    ax.set_title("HIP 70253   /   Keck NIRC2 L′   /   2022-02-12",fontsize=10)
    fig.tight_layout(pad=.2);fig.savefig('nirc2.png',dpi=180,bbox_inches='tight',pad_inches=.03)

if __name__=='__main__':
    cache=Path(sys.argv[1] if len(sys.argv)>1 else 'cache')
    cache.mkdir(parents=True,exist_ok=True)
    run(cache)
