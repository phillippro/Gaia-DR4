"""Blind translation from isolated Pan-STARRS field objects in the MUSE white-light image."""
from muse import *
from scipy.ndimage import gaussian_filter
from io import StringIO

def refs():
    raw=(IN/'ps1.tsv').read_text().splitlines()
    rows=[v.split('\t') for v in raw if v.strip() and not v.startswith('#')]
    p=pd.DataFrame(rows[3:],columns=rows[0])
    for k in ('RAJ2000','DEJ2000','imag','iKmag','Nd'):p[k]=pd.to_numeric(p[k],errors='coerce')
    return p
def main():
    cat=refs()
    s=read('matches').query('sn_name==@HCC').iloc[0]
    with fits.open(IN/'MUSE_white.fits') as f:
        hdr=f['DATA'].header
        img=f['DATA'].data.astype(float)
    assert np.isclose(hdr['CD1_1']*3600.,-.2) and np.isclose(hdr['CD2_2']*3600.,.2)
    w=WCS(hdr).celestial
    x0,y0=w.all_world2pix(s.ra_sn,s.dec_sn,0)
    x,y=w.all_world2pix(cat.RAJ2000.to_numpy(),cat.DEJ2000.to_numpy(),0)
    # Use the interior of the field, exclude the galaxy and the SN. No filtering by fit residual.
    keep=(np.maximum(abs(x-x0),abs(y-y0))<27/.2)&(np.hypot(x-x0,y-y0)>12./.2)&np.isfinite(cat.imag)
    J,I=np.indices(img.shape)
    buf=gaussian_filter(np.nan_to_num(img,nan=np.nanmedian(img)),1.5)
    rows=[]
    for j in np.flatnonzero(keep):
        e=-(I-x[j])*.2;n=(J-y[j])*.2
        sel=np.hypot(e,n)<3.5
        idx=np.unravel_index(np.argmax(np.where(sel,buf,-np.inf)),img.shape)
        e0,n0=e[idx],n[idx]
        q=(np.hypot(e-e0,n-n0)<1.4)&np.isfinite(img)
        a=e[q];b=n[q];z=img[q]
        md=np.median(z);p=np.max(z)-md
        def cost(par):
            ex,ny,r,s,h,t,u,v=par
            return h*np.exp(-.5*(((a-ex)/r)**2+((b-ny)/s)**2))+t+u*(a-e0)+v*(b-n0)-z
        best=least_squares(cost,[e0,n0,.45,.45,p,md,0.,0.],
                bounds=([e0-.8,n0-.8,.18,.18,0.,-np.inf,-np.inf,-np.inf],
                        [e0+.8,n0+.8,1.4,1.4,np.inf,np.inf,np.inf,np.inf]),loss='soft_l1',
                f_scale=max(p*.1,1.e-3),x_scale='jac',max_nfev=500)
        assert best.success
        ex,ny,r,s,h,t,u,v=best.x
        rows.append(dict(id=cat.objID[j].strip(),imag=cat.imag[j],east=-(x[j]-x0)*.2,north=(y[j]-y0)*.2,
                  dx=ex,dy=ny,widthx=r*2.355,widthy=s*2.355,peak=h,residual=np.std(best.fun),N=len(z)))
    z=pd.DataFrame(rows)
    print(z.round(4).to_string(index=False))
    dx=z.dx.median();dy=z.dy.median()
    z['distance_to_median']=np.hypot(z.dx-dx,z.dy-dy)
    save(z,'MUSE_registration')
    m=result('MUSE_apertures').query('tag=="fitted"').iloc[0]
    dr=np.hypot(m.dx-dx,m.dy-dy)
    dloo=[np.hypot(m.dx-z.drop(j).dx.median(),m.dy-z.drop(j).dy.median()) for j in z.index]
    rec=dict(n=len(z),dx=dx,dy=dy,median_distance=z.distance_to_median.median(),
             SN_E=m.dx,SN_N=m.dy,separation=dr,max_loo=max(dloo))
    print(save([rec],'MUSE_alignment').round(4).to_string(index=False))
if __name__=='__main__':main()
