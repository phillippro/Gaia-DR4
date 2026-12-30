from imaging import *
from astropy.io import fits
from astropy.wcs import WCS
for p in sorted((P/'wfc').glob('*.fits')):
    k='scr83' if p.name.startswith('icp') else 'futau' if p.name.startswith('iec') else 'delorme'
    f=fits.open(p);h=f[0].header
    for t in f:
        if t.name!='SCI':continue
        w=WCS(t.header,f);d=t.header['EXTVER']
        u=apparent(k,h['EXPSTART']);x,y=w.all_world2pix([u],0)[0]
        ly,lx=t.data.shape
        if not (0<x<lx and 0<y<ly):continue
        xx=round(x);yy=round(y);r=55 if k!='futau' else 213
        x0=max(xx-r,0);y0=max(yy-r,0)
        z=t.data[y0:yy+r,x0:xx+r]
        mask=f['DQ',d].data[y0:yy+r,x0:xx+r]
        image=ndi.gaussian_filter(ndi.median_filter(z,3),.63)
        b,a=np.where(ndi.maximum_filter(image,7)==image)
        m=np.argsort(image[b,a])[::-1][:5]
        print(p.name[:9],h['FILTER'],d,t.data.shape,round(x,1),round(y,1),[(i+x0,j+y0,round(image[j,i]),int(mask[j,i])) for i,j in zip(a[m],b[m])][:4],flush=True)
    f.close()
