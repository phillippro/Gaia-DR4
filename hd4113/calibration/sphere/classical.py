"""Cross-check the 2016 H2 angle with classical ADI and an empirical sky transform.

Use the verified detector crops and one raw 47 Tuc pupil-tracking field. Do not
import any science PSF filtering, registration, instrument-angle or orbit code.
This is a diagnostic on the same exposures, never a new likelihood term.
"""
from pathlib import Path
import csv
import json
import hashlib

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from blind_plate import calibrate

ROOT = Path(__file__).resolve().parents[1] / 'work' / 'sphere'
CROPS = ROOT/'crops'
GRID = 12.0   # mas per output pixel, independent of detector calibration
HALF = 72


def read(folder):
    return json.loads(folder.read_text())


def frames():
    with (ROOT/'inventory.csv').open() as stream:
        rows = [row for row in csv.DictReader(stream) if row['filter']=='B_H,D_H23' and
                ((row['dp_id'].startswith('SPHER.2016-07-20') and row['type'] in
                  ['OBJECT','OBJECT,CENTER','SKY']) or
                 (row['dp_id'].startswith('SPHER.2016-07-19') and row['role']=='flat'))]
    pairs=[]
    for row in sorted(rows,key=lambda item:float(item['mjd'])):
        path=CROPS/(row['dp_id']+'.npy')
        rec=read(path.with_suffix('.json'))
        assert hashlib.sha256(path.read_bytes()).hexdigest()==row['crop_sha256']==rec['crop_sha256']
        frame=np.load(path,allow_pickle=False)[:,0].astype(float)
        assert frame.shape[1:]==(320,320)
        assert rec['header']['ESO DPR TYPE']==row['type']
        pairs.append((rec['header'],frame))
    def stack(kind):
        return np.concatenate([z for h,z in pairs if h['ESO DPR TYPE']==kind])
    # Use extremes of the lamp sequence, with no regression coefficients.
    flats=stack('FLAT,LAMP')
    levels=np.median(flats,axis=(1,2))
    flat=flats[np.argmax(levels)]-flats[np.argmin(levels)]
    flat/=np.median(flat)
    skies=stack('SKY')
    sky=np.median(skies,axis=0)
    bad=(abs(flat-1)>.27)|(np.ptp(skies,axis=0)>95.)|(~np.isfinite(flat*sky))
    bad|=abs(sky-ndi.median_filter(sky,size=3))>80
    flat[bad]=1.
    for h,z in pairs:
        if not h['ESO DPR TYPE'].startswith('OBJECT'):
            continue
        assert h['ESO INS4 COMB ROT']=='PUPIL' and h['EXPTIME']==64
        assert h['ESO INS1 OPTI1 NAME']=='ST_ALC2'
        t0=h['MJD-OBS']
        q0,q1=h['ESO TEL PARANG START'],h['ESO TEL PARANG END']
        assert 0<q1-q0<10.
        frac=(np.arange(len(z))+.5)/len(z)
        time=t0+frac*len(z)*h['ESO DET SEQ1 REALDIT']/86400.
        q=q0+(q1-q0)*frac
        dith=np.array([h['ESO INS1 DITH POSX'],h['ESO INS1 DITH POSY']])
        data=(z-sky)/flat
        for im in data:
            fix=bad|(~np.isfinite(im))|(im>36000)
            im[fix]=ndi.median_filter(im,3)[fix]
        yield h['ESO DPR TYPE'],time,q,dith,data


def centre(stack):
    """Fit four satellite spots with Moffat cores above a local plane."""
    image=np.median(stack,axis=0)
    smooth=ndi.gaussian_filter(np.clip(image,0,np.quantile(image,.999)),7.)
    mid=np.array(np.unravel_index(smooth.argmax(),image.shape))[::-1]
    residual=image-ndi.gaussian_filter(image,5.)
    points=[]
    for ex,ey in ((1,1),(-1,1),(-1,-1),(1,-1)):
        X,Y=mid+np.array([ex,ey])*34
        cut=residual[Y-8:Y+9,X-8:X+9]
        y,x=np.unravel_index(cut.argmax(),cut.shape)
        X,Y=X+x-8,Y+y-8
        y,x=np.mgrid[-6:7,-6:7]
        obs=residual[Y+y,X+x]
        obs=(obs-np.median(obs))/np.ptp(obs)
        def loss(v):
            dx,dy,a,w,c,u,v1=v
            shape=(1+((x-dx)**2+(y-dy)**2)/w**2)**(-2.5)
            return (a*shape+c+u*x+v1*y-obs).ravel()
        fit=least_squares(loss,[0,0,1.,3.,0,0,0],loss='soft_l1',f_scale=.06,
                          bounds=([-2,-2,0.,1.,-1.,-.3,-.3],[2,2,2.,5.,1.,.3,.3]))
        assert fit.success and fit.x[2]>.5
        points.append([X+fit.x[0],Y+fit.x[1]])
    points=np.array(points)
    # Intersect the two straight lines through opposite diffraction spots.
    axes=points[2:]-points[:2]
    f=np.linalg.solve(np.column_stack((axes[0],-axes[1])),points[1]-points[0])
    assert np.all(abs(f-.5)<.02),f
    return points[0]+f[0]*axes[0],points


def register():
    data=[]
    anchors=[]
    for kind,time,q,dith,cube in frames():
        if kind=='OBJECT,CENTER':
            c,spots=centre(cube)
            anchors.append((time.mean(),c-dith,spots))
        else:
            data.extend(zip(time,q,np.broadcast_to(dith,(len(cube),2)),cube))
    assert len(anchors)==2 and len(data)==64
    t=np.array([r[0] for r in anchors])
    p=np.array([r[1] for r in anchors])
    assert t[0]<data[0][0]<data[-1][0]<t[1] and np.max(abs(p[0]-p[1]))<.5
    y,x=np.mgrid[-HALF:HALF+1,-HALF:HALF+1]
    registered=[]
    for epoch,q,delta,raw in data:
        c=delta+p[0]+(p[1]-p[0])*(epoch-t[0])/(t[1]-t[0])
        registered.append(ndi.map_coordinates(raw,[c[1]+y,c[0]+x],order=3))
    meta=dict(centre_times=t.tolist(),star_xy=p.tolist(),
              spots=[row[2].tolist() for row in anchors])
    return np.array(registered),np.array([r[1] for r in data]),meta


def transfer(plate,dq):
    """Apply the change in parallactic angle between field and science exposures."""
    c,s=np.cos(np.radians(dq)),np.sin(np.radians(dq))
    return np.stack((np.stack((c,s),axis=-1),np.stack((-s,c),axis=-1)),axis=-2)@plate


def classical(stack,matrices):
    # Subtract the median PSF in detector coordinates. Then resample on sky.
    residual=stack-np.median(stack,axis=0)
    residual-=ndi.gaussian_filter(residual,(0,5,5))
    y,x=np.mgrid[-57:58,-57:58]
    sky=np.vstack((x.ravel(),y.ravel()))*GRID
    result=[]
    for im,m in zip(residual,matrices):
        detector=np.linalg.solve(m,sky)
        result.append(ndi.map_coordinates(im,detector[::-1]+HALF,order=3).reshape(x.shape))
    return np.array(result)


def fit(image):
    # Find the brightest smoothed peak over the whole annulus, no PA prior.
    y,x=np.mgrid[-57:58,-57:58]
    radius=np.hypot(x,y)*GRID
    valid=(radius>470)&(radius<600)
    sm=ndi.gaussian_filter(image,1.)
    pos=np.unravel_index(np.argmax(np.where(valid,sm,-np.inf)),sm.shape)
    col,row=x[pos],y[pos]
    loc=(np.hypot(x-col,y-row)<=4.8)
    z=image[loc]
    x=x[loc]-col
    y=y[loc]-row
    z=(z-np.median(z))/np.ptp(z)
    def loss(v):
        a,b,height,sig,c,u,w=v
        return height*np.exp(-.5*((x-a)**2+(y-b)**2)/sig**2)+c+u*x+w*y-z
    sol=least_squares(loss,[0,0,1,1.6,0,0,0],loss='soft_l1',f_scale=.1,
                      bounds=([-3,-3,.1,.65,-1,-.3,-.3],[3,3,2,3.5,1,.3,.3]))
    assert sol.success
    a,b,h,sig=sol.x[:4]
    east,north=(col+a)*GRID,(row+b)*GRID
    return dict(east_mas=east,north_mas=north,separation_mas=np.hypot(east,north),
                pa_deg=np.degrees(np.arctan2(east,north))%360,
                fwhm_mas=2.35482*sig*GRID,peak=sm[pos])


def source(en,matrices):
    xy=np.linalg.inv(matrices)@np.array(en,dtype=float)
    y,x=np.mgrid[-HALF:HALF+1,-HALF:HALF+1]
    d2=(x-xy[:,0,None,None])**2+(y-xy[:,1,None,None])**2
    return np.exp(-.5*d2/1.57**2)


def run():
    plate,q0,meta,omit=calibrate()
    stack,q,centres=register()
    matrices=transfer(plate,q-q0)
    products=classical(stack,matrices)
    image=np.median(products,axis=0)
    results={'all':fit(image)}
    for key,index in [('odd',slice(0,None,2)),('even',slice(1,None,2))]:
        # Rebuild the static PSF in each disjoint sample.
        results[key]=fit(np.median(classical(stack[index],matrices[index]),axis=0))
    # Internal calibration check. Change one field star at a time, leaving
    # the science pixels fixed, and measure the motion of the inferred point.
    east,north=[results['all'][k+'_mas'] for k in ('east','north')]
    xy=np.linalg.inv(matrices)@np.array([east,north])
    test=np.array([np.mean((transfer(p,q-q0)@xy[:,:,None])[:,:,0],axis=0) for p in omit])
    dpa=np.degrees(np.arctan2(test[:,0],test[:,1]))-results['all']['pa_deg']
    meta['max_omit_change_deg']=float(np.max(abs(dpa)))
    print('Full annulus search',results,'plate',{k:v for k,v in meta.items() if not isinstance(v,list)},flush=True)
    # A detector source in a noiseless simulated stack should round-trip
    # through median subtraction, derotation, filtering and centroiding.
    tests=[]
    for en in [(328,422),(-379,380),(-215,-489),(493,-204)]:
        injected=source(en,matrices)
        out=fit(np.median(classical(injected,matrices),axis=0))
        error=np.hypot(out['east_mas']-en[0],out['north_mas']-en[1])
        tests.append(dict(input_mas=en,recovered=out,error_mas=error))
        assert error<1.,error
    report=dict(inputs='H2, 2016 July 20, median ADI, 470 to 600 mas at all PAs',
                n=len(q),parallactic_angle_deg=[float(q.min()),float(q.max())],
                field=meta,anchors=centres,results=results,roundtrip=tests)
    outdir=ROOT/'classical'
    outdir.mkdir(exist_ok=True)
    np.savez_compressed(outdir/'sky.npz',image=image,grid_mas=GRID,parang=q,plate=plate)
    (outdir/'check.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('Noiseless injected-source round-trip errors (mas)',[t['error_mas'] for t in tests])


if __name__=='__main__':
    run()
