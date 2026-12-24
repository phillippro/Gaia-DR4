"""Independent IRDIS north checks on archived observations of 47 Tuc.
An unconstrained similarity transform is fitted to sources in each beam.
The manual rotation and scale are only used to identify the field.
"""
import io
import json
import csv
import subprocess
import sys
import numpy as np
from scipy.ndimage import median_filter, gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from astropy.io import fits
from archive import OUT,rawfile
from extract import fits_sum,sha
from detector import daophot
from register import STRETCH,NORTH,PUPIL

DIR=OUT/'fields'
def catalog(date,dr=4):
    table='field_bright' if dr==4 else 'field_gaia3'
    with (OUT/('cal/'+table+'.csv')).open() as f:
        rows=list(csv.DictReader(f))
    def col(k):return np.array([float(row[k] or 'nan') for row in rows])
    # Orthonormal coordinates at centre of the small field, in mas.
    da=np.deg2rad(col('ra')-5.99)
    dec=np.deg2rad(col('dec'));d0=np.deg2rad(-72.091)
    x=np.cos(dec)*np.sin(da)
    y=np.sin(dec)*np.cos(d0)-np.cos(dec)*np.cos(da)*np.sin(d0)
    pmx=col('pmra');pmy=col('pmdec')
    pmx=np.where(np.isfinite(pmx),pmx,np.nanmedian(pmx))
    pmy=np.where(np.isfinite(pmy),pmy,np.nanmedian(pmy))
    z=(180/np.pi)*(y+1j*x)*3.6e6+(date-col('ref_epoch'))*(pmy+1j*pmx)
    ok=(np.hypot(col('ra_error'),col('dec_error'))<10)&np.isfinite(z)
    index=np.argsort(col('phot_g_mean_mag')[ok])
    return z[ok][index],np.array([row['source_id'] for row in rows])[ok][index]

def findstars(frame,relaxed=False):
    # Local maxima in the median-filtered high-pass image, centroided without smoothing.
    med=median_filter(frame,3)
    sm=gaussian_filter(med,1.25)-gaussian_filter(med,6)
    y,x=np.mgrid[:1024,:1024]
    good=(x>43)&(x<974)&(y>38)&(y<987)
    noise=1.483*np.median(np.abs(sm[good]-np.median(sm[good])))
    iy,ix=np.where((maximum_filter(sm,11)==sm)&good&(sm>(4 if relaxed else 6)*noise))
    rank=np.argsort(-sm[iy,ix])[:80]
    stars=[]
    for i in rank:
        x0,y0=ix[i],iy[i]
        a,b,amp,sig,err=daophot(frame,[x0,y0],0,rad=5,scale=1.64)
        if .98<sig<(3.19 if relaxed else 3.1) and np.hypot(a-x0,b-y0)<2 and amp>(4 if relaxed else 6)*err:
            stars.append((a,b,amp,sig,err))
    if len(stars)<7 and not relaxed:return findstars(frame,True)
    if len(stars)<4:return np.empty((0,5))
    return np.array(stars)
def wrap(t):
    return (t+180)%360-180
def fit(z,w):
    x=z-z.mean()
    b=np.vdot(x,w-w.mean())/np.vdot(x,x)
    return w.mean()-b*z.mean(),b
def xy(z):
    return np.column_stack([z.real,z.imag])
def identify(z,cat,approx):
    # Candidate origins voted by pairs of matches. Use only bright sources for
    # identification, then re-match all detections. Initial north tolerance 9 deg.
    v=z[:35];u=cat[:70]
    i,j=np.triu_indices(len(v),1)
    use=abs(v[i]-v[j])>220
    i=i[use];j=j[use]
    du=u[:,None]-u
    shifts=[]
    for f,t in zip(i,j):
        b=du/(v[f]-v[t])
        q,p=np.where((abs(abs(b)-12.25)<.20)&(np.abs(wrap(np.angle(b,deg=True)-approx))<9))
        if len(q):shifts.extend(zip(u[q]-b[q,p]*v[f],b[q,p]))
    if not shifts:raise ValueError('no matching pairs')
    tree=cKDTree(xy(cat))
    def query(a,b):
        d,k=tree.query(xy(a+z*b))
        return d,k
    def score(ab):
        d,_=query(*ab)
        return np.sum(np.maximum(0,1-(d/45)**2))
    a,b=max(shifts,key=score)
    for lim in [65,45,32,24,20,16,16]:
        d,k=query(a,b)
        ix=np.where(d<lim)[0]
        if len(ix)<4:raise ValueError(('few matches',len(ix),a,b,lim))
        if len(set(k[ix]))<len(ix):raise ValueError('nonunique')
        a,b=fit(z[ix],cat[k[ix]])
    return a,b,ix,k[ix]
def solve(stars,date,approx,dr):
    cat,ids=catalog(date,dr)
    z=STRETCH*(stars[:,1]-512)-1j*(stars[:,0]-512)
    a,b,ix,ki=identify(z,cat,approx)
    n=len(ix);w=cat[ki];z=z[ix]
    jack=np.array([fit(np.delete(z,i),np.delete(w,i))[1] for i in range(n)])
    theta=np.angle(b,deg=True)
    return dict(release=dr,n=n,correction=theta,residual=wrap(theta-approx),scale=abs(b),
        jack_angle=np.std(np.angle(jack/b,deg=True))*np.sqrt(n-1),jack_scale=np.std(abs(jack))*np.sqrt(n-1),
        rms=np.mean(abs(a+b*z-w)**2)**.5,ids=ids[ki].tolist(),star_idx=ix.tolist(),xy_residual=xy(a+b*z-w).tolist())
def detect(row):
    src=rawfile(row)
    with src.open('rb') as f:
        raw=subprocess.run(['gzip','-dc'],stdin=f,capture_output=True,check=True).stdout
    with fits.open(io.BytesIO(raw),memmap=False) as f:
        primary=f[0];h=primary.header
        start=primary.fileinfo()['datLoc'];end=start+primary.fileinfo()['datSpan']
        if (('CHECKSUM' in h and fits_sum(memoryview(raw)[:end])!=0xffffffff) or h['ARCFILE']!=row['dp_id']+'.fits' or fits_sum(memoryview(raw)[start:end])!=int(h['DATASUM'])
               or abs(h['MJD-OBS']-float(row['mjd_obs']))>1.e-6):raise IOError('bad field '+str(src))
        d=primary.data.reshape(-1,1024,2048)
        image=np.median(d,axis=0)
        mode=h['ESO INS4 COMB ROT']
        if mode=='PUPIL':
            par=(h['ESO TEL PARANG START']+h['ESO TEL PARANG END'])/2
            correction=PUPIL+par
        elif mode=='FIELD':
            par=None;correction=h['ESO INS4 DROT2 POSANG']
        else:raise ValueError(mode)
        year=int(h['DATE-OBS'][:4])
        ans=dict(dp_id=row['dp_id'],time=h['DATE-OBS'],date=2000.+(h['MJD-OBS']-51544.5)/365.25,mode=mode,
                 par=par,checksum=h.get('CHECKSUM'),datasum=h['DATASUM'],rotation=correction,north=NORTH.get(year,-1.77),stop=h['ESO INS1 OPTI1 NAME'],
                 apodizer=h.get('ESO INS4 OPTI3 NAME'),sha256=sha(src),program=h['ESO OBS PROG ID'],ndit=len(d))
        ans['stars']=[findstars(image[:,x:x+1024]).tolist() for x in (0,1024)]
    return ans

def process(row):
    prefix=DIR/row['dp_id']
    path=DIR/(row['dp_id']+'.json')
    if path.exists():info=json.loads(path.read_text())
    else:
        info=detect(row);path.write_text(json.dumps(info,indent=1)+'\n')
    approx=info['rotation']+info['north']
    vals=[]
    for ch,num in enumerate(info['stars']):
        stars=np.array(num)
        if len(stars)<4:
            print(info['time'][:10],ch,'insufficient stars',flush=True);continue
        for dr in [4,3]:
            try:r=solve(stars,info['date'],approx,dr)
            except ValueError as e:
                print(info['time'][:10],ch,len(stars),dr,'failed',e,flush=True)
                continue
            print(info['time'][:10],info['mode'],ch,dr,len(stars),r['n'],'north %+.3f (%.3f) delta %+.3f scale %.4f (%.4f) rms %.1f'%(
                  wrap(r['correction']-info['rotation']),r['jack_angle'],r['residual'],r['scale'],r['jack_scale'],r['rms']),flush=True)
            vals.append(dict(dp_id=row['dp_id'],mode=info['mode'],channel=ch,stop=info['stop'],rotation=info['rotation'],
                             north=wrap(r['correction']-info['rotation']),reference=info['north'],**r))
    return vals

def main():
    DIR.mkdir(exist_ok=True)
    from sources import fields
    selected=fields()
    answers=[]
    for row in selected:
        if len(sys.argv)==1 or any(v in row['dp_id'] for v in sys.argv[1:]):answers.extend(process(row))
    if len(sys.argv)==1 and answers:
        (DIR/'matches.json').write_text(json.dumps(answers,indent=1)+'\n')
        keep=[k for k in answers[0] if k not in ('ids','star_idx','xy_residual')]
        with (DIR/'checks.csv').open('w') as file:
            writer=csv.DictWriter(file,fieldnames=keep,extrasaction='ignore');writer.writeheader();writer.writerows(answers)
if __name__=='__main__':main()
