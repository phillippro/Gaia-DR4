"""Detect NIRC2 dither positions and carry forward unwarped pixel stamps.

These are detector-level checks. Preserve relevant raw pixels, use a nearby
dither to remove stationary defects and the thermal background, and record
the approximate catalog pointing separately from any PSF measurements.
"""
from ao_get import *
from astropy.io import fits
from collections import defaultdict
import datetime,math
import numpy as np
from scipy.ndimage import maximum_filter,gaussian_filter,median_filter
G={x['source_id']:x for x in rd(P/'input/perspective.csv')}
targets={r['key']:r for r in rd(P/'targets.csv')}
def date(h):
    s=h['DATE-OBS'].split('T')[0]+'T'+h['UT']
    d=datetime.datetime.strptime(s.split('.')[0],'%Y-%m-%dT%H:%M:%S')
    if '.'in s:d+=datetime.timedelta(seconds=float('0.'+s.split('.')[1]))
    return (d-datetime.datetime(1858,11,17)).total_seconds()/86400.+.5*h['ITIME']*h['COADDS']/86400.
def project(k,h,mjd):
    meta=targets[k[:3]];B=G[meta['b_id']];A=G[meta['a_id']]
    year=2000.+(mjd-51544.5)/365.25
    # Catalog prediction is only a pointing check. At these scales a few
    # tenths of an arcsecond in header offsets cannot identify close pairs.
    def diff(g):
        def w(key):
            return float(g[key])if g[key]and g[key]!='null'else float(A[key])
        t=year-float(g['ref_epoch'])
        return np.array([(float(g['ra'])-float(h['RA']))*np.cos(np.radians(float(g['dec'])))*3600.+w('pmra')*t/1000.,
                          (float(g['dec'])-float(h['DEC']))*3600.+w('pmdec')*t/1000.])
    x,y=diff(A),diff(B)
    return x,y
def detector(h):
    pre=h['DATE-OBS']<'2015-04-13'
    wide=h['CAMNAME'].lower()=='wide'
    px=39.686 if wide else 9.952 if pre else 9.971
    pa=h['ROTPOSN']-h['INSTANGL']
    if 'vertical'in h['ROTMODE'].lower():pa+=h['PARANG']
    pa-=0. if wide else .252 if pre else .262
    th=np.radians(pa)
    R=px*np.array([[-np.cos(th),np.sin(th)],[np.sin(th),np.cos(th)]])
    return pa,px,R
def modes(x):
    return (x['DATE-OBS'],x['CAMNAME'],x['NAXIS1'],x['NAXIS2'],x['FWINAME'],x['FWONAME'])
def load(k,root):
    index=rd(A/f'raw_{k}.csv');g=files(k,root)
    assert len(index)==len(g)
    groups=defaultdict(list)
    for i,(record,path)in enumerate(g):
        assert path.name==index[i]['file']and sha(path)==index[i]['hash']
        h=fits.getheader(path)
        assert h['CAMNAME']in ('wide','narrow')
        groups[modes(h)].append((i,path,h))
    return groups
def find(y):
    # Remove hot isolated pixels in detection only. Find disconnected
    # peaks after a coarse sky removal. Return positions in native pixels.
    cut=5
    u,v=y.shape
    b=y[:u-u%2,:v-v%2].reshape(u//2,2,v//2,2)
    z=np.mean(b,axis=(1,3))
    sm=gaussian_filter(z,1.)
    peak=sm-gaussian_filter(sm,6.)
    sig=max(.025,1.4826*np.median(abs(peak[::4,::3])))
    peak[:cut]=peak[-cut:]=-99999.
    peak[:,:cut]=peak[:,-cut:]=-99999.
    j,i=np.where((peak==maximum_filter(peak,9)) & (peak>6.*sig))
    order=np.argsort(peak[j,i])[::-1]
    q=[]
    for h in order[:75]:
        x=2*i[h];w=2*j[h]
        a=y[w-5:w+7,x-5:x+7]
        a=a-np.median(a)
        # Positive multi-pixel profile rather than a hot pixel.
        z=a[2:10,2:10]
        lc=np.sort(z.ravel())[::-1]
        if lc[5]<max(sig*3.,.015*lc[0]):continue
        if lc[1]<.19*lc[0]:continue
        m=median_filter(a,size=3)
        i0,j0=np.unravel_index(np.argmax(gaussian_filter(m,1.)),m.shape)
        x+=j0-5;w+=i0-5
        q.append((int(x),int(w),float(peak[j[h],i[h]]/sig),float(lc[0])))
        if len(q)==5:break
    return q
def patch(d,x,y,r=51):
    s=r*2+1
    z=np.full((s,s),np.nan,np.float32)
    j=max(y-r,0);k=min(y+r+1,d.shape[0])
    a=max(x-r,0);b=min(x+r+1,d.shape[1])
    z[j-y+r:k-y+r,a-x+r:b-x+r]=d[j:k,a:b]
    return z
def measure(k,root):
    g=load(k,root)
    out=[];raw=[];bg=[];anchors=[]
    for rows in g.values():
        x=[]
        for i,path,h in rows:
            b=fits.getdata(path).astype(np.float32)/h['COADDS']
            sky=float(np.median(b[::8,::8]))
            x.append(b-sky)
        for n,(i,path,h)in enumerate(rows):
            jd=date(h)
            pa,px,M=detector(h)
            a,b=project(k,h,jd)
            hdr=math.degrees(math.atan2(h['CD1_2'],h['CD2_2']))if 'CD2_2'in h else float('nan')
            o=np.array([h['CRPIX1']-1.,h['CRPIX2']-1.])
            # Dither-separated frames and similar integration times.
            # Establish a frame-level offset even if the telescope
            # coordinates are rounded to the nearest few pixels.
            shift=np.array([[(m['RA']-h['RA'])*np.cos(np.deg2rad(h['DEC'])),m['DEC']-h['DEC']]for _,_,m in rows])*3600.
            good=np.flatnonzero((np.linalg.norm(shift,axis=1)>.055*px)&(np.array([m['ITIME'] for _,_,m in rows])==h['ITIME']))
            good=good[np.argsort(abs(good-n))[:6]]
            if len(good):
                ref=np.median(np.stack([x[l]for l in good]),axis=0,overwrite_input=True)
                sub=x[n]-ref
            else:ref=np.zeros_like(x[n]);sub=x[n]
            pts=find(sub)
            rec=dict(key=k,i=i,file=path.name,mjd=jd,date=h['DATE-OBS'],filter=h['FWINAME'],pupil=h['FWONAME'],mode=h['ROTMODE'],
                     cam=h['CAMNAME'],nx=h['NAXIS1'],ny=h['NAXIS2'],exp=h['ITIME'],nexp=h['COADDS'],pa=pa,pa_koa=hdr,px=px,
                     el=h['EL'],parang=h['PARANG'],nref=len(good),refs=' '.join(str(rows[j][0])for j in good),
                     npts=len(pts),Bxi=(o+np.linalg.solve(M,b*1000.))[0],Byi=(o+np.linalg.solve(M,b*1000.))[1],
                     Ax=a[0],Ay=a[1],Bx=b[0],By=b[1],E_BA=(b-a)[0],N_BA=(b-a)[1])
            out.append(rec)
            for j,(xc,yc,s,peak)in enumerate(pts):
                ac=M@(np.array([xc,yc])-o)/1000.
                row=dict(**rec,index=len(raw),rank=j,x=xc,y=yc,det=s,peak=peak,dA=np.linalg.norm(ac-a),dB=np.linalg.norm(ac-b),
                      east=ac[0],north=ac[1],offB_e=ac[0]-b[0],offB_n=ac[1]-b[1])
                anchors.append(row)
                raw.append(patch(x[n],xc,yc));bg.append(patch(ref,xc,yc))
    print(k,len(out),len(raw),sum(r['nref']>0 for r in out),flush=True)
    save(A/f'headers_{k}.csv',sorted(out,key=lambda r:r['i']))
    save(A/f'peaks_{k}.csv',anchors)
    np.savez_compressed(root/'nirc2'/k/'chips.npz',raw=np.array(raw),bg=np.array(bg))
if __name__=='__main__':
    for k in sys.argv[2:]:measure(k,Path(sys.argv[1]))
