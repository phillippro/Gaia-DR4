"""Independent measurements in HST detector images of the close doubles.
The two dither positions and filters are calibration tests, never four epochs.
"""
import csv,hashlib,sys,warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.optimize import least_squares
from scipy import ndimage as ndi
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr
warnings.filterwarnings('ignore',category=FITSFixedWarning)
P=Path(__file__).resolve().parent
D=P/'nicmos';JD=2455197.5+7.5*365.25
def save(p,rows):
    with open(p,'w',newline='') as h:
        w=csv.DictWriter(h,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def orient(w,c):
    sky=w.pixel_to_world(*np.array(c).T)
    return np.array([a.mas for a in sky[0].spherical_offsets_to(sky[1])])
def corrected(h,w,pix,band):
    assert h['IDCTAB']=='nref$s8d1954tn_idc.fits'
    tab=fits.getdata(P/'data'/'s8d1954tn_idc.fits')
    r,=[t for t in tab if t['DETCHIP']=='1' and t['DIRECTION']=='FORWARD' and t['FILTER']==band]
    x,y=(pix+1.-[r['XREF'],r['YREF']]).T
    v=np.array([y,x,y*y,x*y,x*x])
    z=np.array([[r['C'+key+m] for m in ['10','11','20','21','22']] for key in 'XY'])@v
    # The tangent axes are oriented by the mapped +Y column. CX10 is zero.
    assert abs(r['CX10'])<1e-9 and r['CY10']>0 and np.linalg.det(w.wcs.cd)<0.
    s,c=w.wcs.cd[:,1]/np.linalg.norm(w.wcs.cd[:,1])
    return 1e3*np.array([[-c,s],[s,c]])@(z[:,1]-z[:,0])
def apparent(key,mjd):
    # Catalog proper motion for finding the primary only. The positional
    # search region is intentionally much wider than the annual parallax.
    with open(P/'targets.csv') as f:ids=next(r for r in csv.DictReader(f) if r['key']==key)
    with open(P/'data'/'gaia.csv') as f:r=next(x for x in csv.DictReader(f) if x['source_id']==ids['a_id'])
    dt=(mjd+2400000.5-JD)/365.25/3.6e6
    dec=float(r['dec'])
    return [float(r['ra'])+dt*float(r['pmra'])/np.cos(np.deg2rad(dec)),dec+dt*float(r['pmdec'])]
def seeds(x,bad,w,ref,band):
    y=ndi.gaussian_filter(ndi.median_filter(x,3),.63)
    cand=(ndi.maximum_filter(y,5)==y)&(y>0)
    cand[:4]=cand[-4:]=False;cand[:,:4]=cand[:,-4:]=False
    yy,xx=np.where(cand)
    dr,dc=(w.all_pix2world(np.c_[xx,yy],0)-ref).T
    ok=np.hypot(dr*np.cos(np.deg2rad(ref[1])),dc)<(1.1 if band=='F132N' else 4.4)/3600.
    inds=np.argsort(y[yy,xx])[::-1]
    pos=[]
    for i in inds:
        if not ok[i] or bad[yy[i],xx[i]]:continue
        a=[xx[i],yy[i]]
        if pos:
            r=np.linalg.norm(orient(w,[pos[0],a]))
            if not 375.<r<1650.:continue
        pos.append(a)
        if len(pos)==2:break
    assert len(pos)==2
    return np.array(pos,dtype=float)
def centers(im,err,bad,seed,band,mode):
    # Stationary local background and two pixel-integrated, circular cores.
    # Both stars share a shape. Alternative estimators test wings and sampling.
    y,x=np.indices(im.shape)
    radii={'F170M':4.6,'F110W':3.35,'F132N':2.7,'F127M':2.8,'F139M':2.9,'F153M':3.05}
    size=radii.get(band,3.);small=size<=3.05
    if 'wide' in mode:size*=1.5
    d1,d2=[np.hypot(x-a,y-b) for a,b in seed]
    mask=(~bad)&np.isfinite(im+err)&(np.minimum(d1,d2)<=size)
    t=im[mask];x=x[mask];y=y[mask]
    peak=np.array([im[int(j),int(i)] for i,j in seed]);assert min(peak)>0
    if mode.startswith('centroid'):
        p=seed.copy()
        for j in range(12):
            for i,c in enumerate(p):
                d=np.hypot(x-c[0],y-c[1])
                use=(d<np.hypot(x-p[1-i,0],y-p[1-i,1]))&(d<.93*size)
                weights=use*np.maximum(t,0.)*np.exp(-.5*(d/(.56*size))**2)
                p[i]=np.average(np.c_[x,y],axis=0,weights=weights)
        return p,peak,np.nan,np.nan
    err=np.hypot(np.maximum(err[mask],np.median(err[mask])),max(.015*min(peak),.08))
    if 'uniform' in mode:err[:]=np.median(err)
    a,b=leggauss(5);xg=x[:,None,None]+a[None,:,None]*.5;yg=y[:,None,None]+a[None,None,:]*.5
    weights=(b[:,None]*b[None,:])*.25
    t0=.38*size
    def evaluate(u,ret=False):
        z=np.full_like(x,u[7],dtype=float)
        for j,(X,Y) in enumerate(u[:4].reshape(2,2)):
            w=u[6]
            if 'moffat' in mode:
                # Moffat beta=2.5. w is a core width parameter.
                r2=(xg-X)**2+(yg-Y)**2
                p=((1+r2/(3.5*w*w))**-2.5*weights).sum((1,2))
                p*=1.5/(np.pi*3.5*w*w)
            else:
                def prob(r):return ndtr((r+.5)/w)-ndtr((r-.5)/w)
                p=prob(x-X)*prob(y-Y)
            z+=p*u[4+j]
        return (z-t)/err
    init=np.r_[seed.ravel(),peak*(np.pi*(t0*t0)+1.),t0,0.]
    lo=np.r_[seed.ravel()-1.7,.3*peak,.24,-.45*max(peak)]
    hi=np.r_[seed.ravel()+1.7,150*peak,2*size,.65*max(peak)]
    r=least_squares(evaluate,init,bounds=(lo,hi),x_scale='jac',loss='soft_l1',f_scale=2.5)
    assert r.success and np.abs(r.x[:4]-init[:4]).max()<1.65
    return r.x[:4].reshape(2,2),r.x[4:6],r.x[6],np.sqrt(np.mean(r.fun**2))
def read(path):
    name=path.name;key='j1707' if name.startswith('n8yj09') else 'j0915' if name.startswith(('n8yj10','ibkp03')) else 'j1520'
    with fits.open(path) as f:
        f.verify('exception')
        h=f[0].header;w=WCS(f['SCI'].header,f)
        ref=[h['RA_TARG'],h['DEC_TARG']];band=h['FILTER']
        assert name.startswith(h['ROOTNAME'].strip().lower())
        start=h['EXPSTART'];end=h['EXPEND'];d=.5*(start+end)
        instrument=h['INSTRUME'];nic=instrument=='NICMOS'
        assert nic or w.sip is not None
        img=f['SCI'].data.astype(float);err=f['ERR'].data.astype(float)
        dq=f['DQ'].data.astype(int)&65535
        # NICMOS 2048 is signal in read zero. Do not discard valid bright cores.
        bad=((dq&(~2048 if nic else 65535))!=0)|~np.isfinite(img+err)
        seed=seeds(img,bad,w,apparent(key,d),band)
        audit=dict(key=key,file=name,instrument=instrument,band=band,start=start,end=end,mjd=d,
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'+name)
        row=[]
        for mode in ['moffat','moffat_wide','gauss','gauss_uniform','gauss_wide','centroid']:
            pix,flux,width,score=centers(img,err,bad,seed,band,mode)
            v0=orient(w,pix);v=corrected(h,w,pix,band) if nic else v0
            row.append(dict(key=key,file=name,mjd=d,instrument=instrument,band=band,model=mode,xA=pix[0,0],yA=pix[0,1],
                xB=pix[1,0],yB=pix[1,1],east=v[0],north=v[1],sep=np.linalg.norm(v),pa=np.rad2deg(np.arctan2(*v))%360,
                width=width,ratio=flux[1]/flux[0],diagnostic=score,header_e=v0[0],header_n=v0[1]))
    return audit,row
def main():
    rows=[];history=[]
    for p in sorted(D.glob('*.fits')):
        a,r=read(p);history.append(a);rows.extend(r)
        print(p.name,r[0]['band'],*[round(r[0][k],3) for k in ['east','north','sep','pa','ratio']],flush=True)
    save(P/'hst_archive.csv',history);save(P/'hst_positions.csv',rows)
    stats=[]
    for key,ins in sorted(set((x['key'],x['instrument']) for x in rows)):
        s=[r for r in rows if r['key']==key and r['instrument']==ins]
        x=np.array([[r['east'],r['north']] for r in s])
        z=np.median(x,axis=0);sep=np.linalg.norm(z);angle=np.rad2deg(np.arctan2(*z))%360
        # Centroids are strongly correlated within filter and epoch.
        # Keep full estimator scatter and a single conservative plate floor.
        floor=(6 if ins=='NICMOS' else 12)
        v=np.std(x,axis=0)
        sc=.006*sep;rot=np.deg2rad(.35)*sep
        stmp=np.hypot(floor,max(v))
        mjd=np.mean([r['mjd'] for r in s])
        stats.append(dict(key=key,cam=ins,n=len(set(r['file'] for r in s)),mjd=mjd,sep=sep,pa=angle,east=z[0],north=z[1],
                         sigma_r=np.hypot(stmp,sc),sigma_t=np.hypot(stmp,rot),sigma_E=v[0],sigma_N=v[1],max_shift=max(np.linalg.norm(x-z,axis=1))))
        print(key,ins,np.round([*z,sep,angle,*v,stmp],2),flush=True)
    save(P/'hst_visits.csv',stats)
if __name__=='__main__':main()
