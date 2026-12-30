"""Audit the NIRI detector data and retain compact stamps only.

The Gaia/Keck reference vector to B enters only a generous search window.
Use HDU 1 in zero-based indexing. Divide by the number of coadds to
check the pixel regime of individual integrations. No flat-field
correction is assumed. Astrometry is provisional until distortion,
orientation, persistence, saturation and dither checks are made.
"""
from gem_field import *
from astropy.io import fits
import numpy as np,io
from scipy.ndimage import gaussian_filter,maximum_filter,median_filter
from collections import defaultdict
ST=P/'ao'/'niri'
def readout(f,r):
    raw=f.read_bytes()
    assert hashlib.md5(raw).hexdigest()==r['md5']
    a=bz2.decompress(raw)
    assert hashlib.md5(a).hexdigest()==r['data_md5']
    with fits.open(io.BytesIO(a))as hd:
        assert len(hd)==2
        g=hd[0].header;h=hd[1].header
        assert g['INSTRUME']=='NIRI'
        u=int(g['COADDS']);sec=g['EXPTIME']
        y=hd[1].data.astype(float)/u
    t=g.get('MJD_OBS',h.get('MJD_OBS'))
    assert t>50000. and abs(sec*u-float(r['t']))<.3
    cd=np.array([[h[f'CD{i}_{j}']for j in (1,2)]for i in (1,2)])*3600000.
    u0,v,w=np.linalg.svd(cd)
    rot=u0@w
    airmass=float(g.get('AIRMASS',1.))
    s=dict(key=r['key'],file=r['name'],date=r['date'],object=r['obj'],label=r['label'],time=t+.5*u*sec/86400.,
       sec=sec,frames=u,mode=g.get('CAMERA'),AO=g.get('AOFOLD',''),lens=g.get('AOFLENS',''),inport=g['INPORT'],
       filt=g['FILTER1']if g['FILTER1'].lower()not in ('open','pk50_g0201')else g['FILTER2'],
       f1=g['FILTER1'],f2=g['FILTER2'],f3=g['FILTER3'],ndavg=g.get('NDAVGS',''),
       mask=g.get('FPMASK',''),pa=g['PA'],
       elevation=g.get('ELEVATIO',''),airmass=airmass,rot=g.get('ROTPOSN',''),rotframe=g.get('FRAME',''),
       sky_pa=np.degrees(np.arctan2(rot[0,1],rot[1,1]))%360.,scale=np.mean(v),stretch=v[0]/v[1]-1.,
       sign=np.sign(np.linalg.det(rot)),cd11=cd[0,0],cd12=cd[0,1],cd21=cd[1,0],cd22=cd[1,1],
       nx=y.shape[1],ny=y.shape[0],xoff=g.get('XOFFSET',''),yoff=g.get('YOFFSET',''),
       guide=g.get('AOAOBJEC',''),data_md5=hashlib.md5(a).hexdigest())
    assert np.isfinite(y).all()
    return y,rot,s,dict(key=r['key'],file=f.name,nbytes=len(a),sha256=hashlib.sha256(raw).hexdigest(),uncompressed=hashlib.sha256(a).hexdigest())
def stamp(y,c,h):
    x,z=map(int,c)
    if min(x,z,y.shape[0]-z-1,y.shape[1]-x-1)<h:raise ValueError(c)
    a=y[z-h:z+h+1,x-h:x+h+1]
    assert a.shape==(2*h+1,2*h+1)
    return a
def centre(z,x,y,h):
    m=stamp(z,[x,y],h)
    iy,ix=np.unravel_index(np.argmax(m),m.shape)
    return np.array([ix+x-h,iy+y-h])
def summary(z,y,c,p):
    x=stamp(y,c,28)
    b=float(np.nanmedian(x))
    s=float(np.nanmedian(abs(x-b))*1.4826)
    k=stamp(z,c,6)
    v=z[c[1],c[0]]
    g=x[15:-15,15:-15]
    return {p+'_'+t:q for t,q in dict(x=c[0],y=c[1],sky=b,noise=s,
                snr=v/max(s,.1),peak=np.nanmax(g),pix=y[c[1],c[0]],high=np.sum(g>=6500.),
                level=np.nanmax(k),negative=np.sum(g<0.)).items()}
def candidates(y,rot,r):
    # The NIRI edges contain many persistent bright pixels. Locate the
    # AO star using a spatial median before convolving. Use unfiltered
    # samples for parameter estimation, including original bad pixels.
    z=median_filter(y,3)
    a=gaussian_filter(z,1.6)
    hot=a-gaussian_filter(a,9.)
    ppeak=gaussian_filter(z,4.2)
    hh=100
    x=ppeak[hh:-hh,hh:-hh]
    y0,x0=np.unravel_index(np.argmax(x),x.shape)
    A=np.array([x0+hh,y0+hh])
    # Offsets in east,north, using the polar factor to remove WCS skew.
    p0=rot.T@np.array([5345.,-2330.])/r['scale']
    coarse=A+np.rint(p0).astype(int)
    def edge(q):return min(*q,y.shape[1]-q[0]-1,y.shape[0]-q[1]-1)
    assert edge(A)>50.,(r,A)
    def pad(u):return np.pad(u,64,constant_values=np.nan)
    if edge(coarse)>-6:
        B=centre(np.nan_to_num(pad(hot),nan=-np.inf),*(coarse+64),24)-64
        stampB=stamp(pad(y),B+64,29)
        vals=summary(pad(hot),pad(y),B+64,'B')
        vals.update(B_x=B[0],B_y=B[1])
    else:
        B=coarse
        vals={'B_x':B[0],'B_y':B[1],'B_snr':0.}
        stampB=np.full((59,59),np.nan)
    en=rot@(B-A)*r['scale']
    r.update(**summary(hot,y,A,'A'),**vals,dE=en[0],dN=en[1],B_edge=edge(B),
             norm=np.linalg.norm(en),offset=np.linalg.norm(B-A-p0))
    return np.stack([stamp(y,A,29),stampB]).astype('float32')
def thermal(files):
    # Sky thermal images have many common hot pixels. Median subtract
    # frames from other dithers, then locate recurrent broad sources.
    med=np.median([y for y,r in files],axis=0)
    peaks=[]
    for i,(y,r) in enumerate(files):
        z=median_filter(y-med,3)
        sm=gaussian_filter(z,5.)-gaussian_filter(z,22.)
        mx=np.nonzero(sm==maximum_filter(sm,27))
        stars=sorted([(sm[j,k],k,j)for j,k in zip(*mx)if min(k,j,sm.shape[0]-j,sm.shape[1]-k)>80],reverse=True)
        for j,(v,x,a)in enumerate(stars[:8]):
            peaks.append(dict(file=r['file'],index=i,rank=j,x=x,y=a,value=v,dx=r['xoff'],dy=r['yoff'],
                     noise=np.std(stamp(sm,[x,a],40))))
    if peaks:save(ST/'peaks_w02.csv',peaks)
def main(root,test=False):
    ST.mkdir(exist_ok=True)
    checks=[];extra=defaultdict(list);out=[];stamps=[]
    path=root/'niri'
    for row in rd(W/'niri.csv'):
        f=path/row['file']
        if test and (not f.is_file()or f.name[:14] not in ('N20080421S0183','N20100211S0256','N20100616S0316','N20110326S0420')):continue
        y,rot,r,t=readout(f,row)
        checks.append(t)
        if r['key']=='w34':
            assert r['AO']=='IN'and r['mode']=='f32'
            v=candidates(y,rot,r)
            r['index']=len(stamps)
            stamps.append(v);out.append(r)
            print(r['file'],r['filt'],r['A_x'],r['A_y'],r['B_x'],r['B_y'],round(r['offset'],1),round(r['B_snr'],1),flush=True)
        else:
            extra[(r['filt'],y.shape,r['frames'])].append((y,r))
            print(r['file'],y.shape,r['filt'],r['frames'],flush=True)
    if test:return
    if extra:
        save(ST/'thermal.csv',[r for v in extra.values()for y,r in v])
        if max(map(len,extra.values()))>=4:thermal(max(extra.values(),key=len))
    save(W/'niri_checks.csv',checks)
    save(ST/'exposures.csv',out)
    np.savez_compressed(ST/'cutouts.npz',img=np.stack(stamps))
    print(len(stamps),len(checks),np.median([r['offset']for r in out]))
if __name__=='__main__':main(Path(sys.argv[1]),'test'in sys.argv)
