"""Detector-level SPHERE/IRDIS reduction from lamp ramps, sky frames and waffle spots."""
from collections import defaultdict
from functools import lru_cache
import numpy as np
from scipy.ndimage import median_filter,gaussian_filter,map_coordinates
from scipy.optimize import least_squares
from archive import metadata,flat_metadata,OUT,NIGHTS
from extract import get, X0,Y0,SIZE
import json

# Filter central wavelengths (microns). Used only to locate satellite spots.
WAVE={'H23':[1.593,1.667],'K12':[2.11,2.251],'J23':[1.19,1.273],'Y23':[1.022,1.076]}
@lru_cache(None)
def groups(night):
    d=defaultdict(list)
    for r in metadata():
        if r['exp_start'].startswith(night):
            d[r['dp_type']].append(r)
    return d

def lamp(night):
    rows=flat_metadata()[night]
    data=np.array([get(r)[1][0] for r in rows],float)
    counts=np.nanmedian(data,axis=(2,3),keepdims=True)
    # Lamp drift allowed. Slope in each pixel against the median illuminated detector
    # response in that beam. Intercept absorbs stable additive offsets.
    x=counts-counts.mean(0)
    g=np.sum(x*data,axis=0)/np.sum(x*x,axis=0)
    residual=data-data.mean(0)-x*g
    frac=np.std(residual,axis=0)/np.ptp(counts,axis=0)
    # Discard large excursions and pixels deviating from a linear response.
    bad=(~np.isfinite(g))|(g<.65)|(g>1.35)|(frac>.014)|(np.abs(g-median_filter(g,(1,5,5)))>.2)
    return np.where(bad,1,g),bad,counts[:,:,0,0]

@lru_cache(None)
def detector(night):
    g,bad,counts=lamp(night)
    rows=groups(night)['SKY']
    skies=np.concatenate([get(r)[1] for r in rows]).astype(float)
    sky=np.nanmedian(skies,axis=0)
    dev=sky-median_filter(sky,(1,5,5))
    bad|=(~np.isfinite(sky))|(np.abs(dev)>80)|(np.nanstd(skies,axis=0)>30)
    return g,bad,sky,counts

def interpolate(data,bad):
    from scipy.ndimage import convolve
    good=(~bad)&np.isfinite(data)
    kernel=np.array([[.5,1.,.5],[1.,0.,1.],[.5,1.,.5]])
    den=convolve(good.astype(float),kernel)
    num=convolve(np.where(good,data,0),kernel)
    z=np.where(good,data,num/np.maximum(.5,den))
    if np.any((~good)&(den==0)):
        lost=(~good)&(den==0)
        z[lost]=median_filter(z,5)[lost]
    return z

def reduce(r,ch):
    night=r['exp_start'][:10]
    g,bad,sky,_=detector(night)
    h,raw=get(r)
    # DIT-scaled background for the short unocculted PSF, matched sky for science.
    bkg=sky[ch]*(h['EXPTIME']/float(groups(night)['SKY'][0]['exposure']))
    stack=(raw[:,ch].astype(float)-bkg)/g[ch]
    return h,np.array([interpolate(frame,bad[ch]|(raw[i,ch]>38000)) for i,frame in enumerate(stack)],dtype='f4')

def daophot(im,guess,half,rad=5,scale=2.,elliptical=False):
    """Fit a local PSF and affine background near a predicted maximum."""
    x0,y0=np.rint(guess).astype(int)
    box=im[y0-half:y0+half+1,x0-half:x0+half+1]
    dy,dx=np.unravel_index(box.argmax(),box.shape)
    x0+=dx-half;y0+=dy-half
    roi=im[y0-rad:y0+rad+1,x0-rad:x0+rad+1].astype(float)
    y,x=np.mgrid[-rad:rad+1,-rad:rad+1]
    roi-=np.median(roi)
    height=max(float(roi.max()),.1)
    roi/=height
    def cost(p):
        a,b,h,w,c0,c1,c2=p[:7]
        u,v=x-a,y-b
        if elliptical:
            l,theta=p[7:]; c,s=np.cos(theta),np.sin(theta)
            arg=((u*c+v*s)/w)**2+((v*c-u*s)/l)**2
        else: arg=(u*u+v*v)/w**2
        return (h*np.exp(-.5*arg)+c0+x*c1+y*c2-roi).ravel()
    lo=[-2.5,-2.5,0,.58*scale,-2,-.5,-.5]
    hi=[2.5,2.5,3,1.95*scale,2,.5,.5]
    init=[0.,0.,1.,scale,0.,0.,0.]
    if elliptical: lo+=[.58*scale,-3.2];hi+=[1.95*scale,3.2];init+=[scale*1.01,.78]
    fit=least_squares(cost,init,bounds=(lo,hi),loss='soft_l1',f_scale=.09,max_nfev=45)
    v=fit.x
    return np.array([x0+v[0],y0+v[1],v[2]*height,v[3],np.std(fit.fun)*height])

def center_guess(im):
    # Broad halo only for first pointing. Astrometric positions come from waffle spots.
    a=gaussian_filter(np.clip(im,0,np.quantile(im,.999)),5)
    y,x=np.unravel_index(a.argmax(),a.shape)
    return np.array([x,y],float)

def spots(im,guess,orientation,wavelength,search=3,elliptical=False):
    if orientation not in ['x','+','X']: raise ValueError(orientation)
    u=(np.arange(4)*90+(45 if orientation.lower()=='x' else 0))*np.pi/180
    rad=wavelength*29.85
    coords=guess+rad*np.column_stack([np.cos(u),np.sin(u)/1.006])
    sharp=im-gaussian_filter(im,3.6*wavelength)
    pos=np.array([daophot(sharp,r,search,rad=max(4,round(3*wavelength)),scale=1.1*wavelength,elliptical=elliptical) for r in coords])
    xy=pos[:,:2]
    centers=(xy[:2]+xy[2:])/2
    return centers.mean(axis=0),centers[1]-centers[0],pos

def firstlook(night,ch):
    g,bad,sky,count=detector(night)
    print(night,ch,'bad fraction',round(bad[ch].mean(),4),'lamp',count[:,ch].round())
    d=groups(night); c=[]
    for r in d['OBJECT,CENTER']:
        h,z=reduce(r,ch)
        a=np.median(z,axis=0)
        wave=WAVE[h['ESO INS1 OPTI2 NAME'][2:]][ch]
        center=center_guess(a)
        dith=np.array([h['ESO INS1 DITH POSX'],h['ESO INS1 DITH POSY']])
        ct,dc,p=spots(a,center,h['ESO OCS WAFFLE ORIENT'],wave,search=9)
        print('start',center+[X0,Y0],dith,'fit',np.round(ct+[X0,Y0],2),'diff',dc.round(2),'contrast',np.round(p[:,2]/p[:,4],1),'sigma',p[:,3].round(2))
        c.append(ct)
    if not d['OBJECT']:return
    from scipy.signal import correlate
    data=[]
    for r in d['OBJECT']:
        h,z=reduce(r,ch)
        data.append((h,np.nanmedian(z,axis=0)))
    nc=np.mean(c,axis=0);xx,yy=nc.round().astype(int)
    l=34
    def field(img):
        im=img[yy-l:yy+l+1,xx-l:xx+l+1].astype(float)
        return (im-gaussian_filter(im,2))
    reference=field(data[-1][1])
    for h,img in data:
        m=correlate(field(img),reference,mode='same')
        dy,dx=np.array(np.unravel_index(m.argmax(),m.shape))-l
        print('dith', int(h['ESO INS1 DITH POSX']),int(h['ESO INS1 DITH POSY']),'measured',dx,dy)
if __name__=='__main__':
    import sys
    for night in sys.argv[1:] or NIGHTS[:1]:
        firstlook(night,0)
        firstlook(night,1)
