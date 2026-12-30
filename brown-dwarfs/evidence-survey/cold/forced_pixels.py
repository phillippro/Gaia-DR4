"""Read public IRSA ZTF cutouts and pack the local detector samples.

Use fixed coordinates for catalogue stars propagated to each image.
The stored windows include masks at all edges. No target detection,
fitted centroid, sign of the flux or proposed period selects a pixel.
"""
from forced_plan import *
import warnings
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.wcs.wcs import NoConvergence
from io import BytesIO
import math
from scipy.ndimage import label
from hashlib import sha256
IDS=dict(A='1566379112632896384',B='1566378730380179712',N='1566378730381121664',C='1566379108337310976',
    D='1566378769035512064',H='1566378803395251456',J='1566379146992635520',K='1566379108338256896',
    L='1566378352423054464',M='1566378356718650880')
def propagated(d):
    g={r['source_id']:r for r in rd(D/'field'/'cohosts.csv')}
    cat=[g[j]for j in IDS.values()]
    x=lambda k:np.array([float(v[k]or '0')for v in cat])
    t=Time([float(v['obsjd'])+.5*float(v['exptime'])/86400. for v in d],format='jd',scale='utc')
    y=t.tcb.jyear-2017.5
    a,b=np.deg2rad([x('ra'),x('dec')])
    ca,sa,cb,sb=np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    I=np.stack([-sa,ca,np.zeros_like(ca)])
    J=np.stack([-ca*sb,-sa*sb,cb])
    w=get_body_barycentric('earth',t).xyz.to_value(u.au).T
    cos=lambda m:np.cos(np.deg2rad(m))
    px=x('parallax')
    dx=y[:,None]*x('pmra')-(w@I)*px
    dy=y[:,None]*x('pmdec')-(w@J)*px
    return np.stack([x('ra')+dx/(3.6e6*cb),x('dec')+dy/3.6e6],-1)
def parse(row,coords,sidelength=10):
    f=R/row['path']
    compressed=f.read_bytes()
    b=gzip.decompress(compressed)
    with fits.open(BytesIO(b),memmap=False)as h:
        assert len(h)==1 and len(b)%2880==0
        H=h[0].header;data=h[0].data
        for col in ('expid','qid','ccdid'):
            assert int(row[col])==int(H[col])
        assert H['FILTER'].strip()[-1]==row['filtercode'][-1]
        assert abs(H['OBSJD']-float(row['obsjd']))<.01/86400.
        assert abs(H['EXPTIME']-float(row['exptime']))<.01
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',category=FITSFixedWarning)
            w=WCS(H)
            try:
                pos=w.all_world2pix(coords,0,tolerance=1.e-8,maxiter=60)
            except NoConvergence as e:
                pos=e.best_solution
            verify=w.all_pix2world(pos,0)
        err=np.max(abs(verify-coords))*3600.
        assert err<.001
        Y,X=data.shape
        x,y=pos[1]
        # The requested centre can lie outside the useful detector in
        # the small gaps. Do not discard possible non-detections here.
        cx,cy=np.rint(pos).astype(int).T
        det=pos+np.array([1536.5-H['CRPIX1'],1540.5-H['CRPIX2']])
        delta=np.c_[cx,cy]-pos
        t=np.arange(-sidelength,sidelength+1)
        pix=cx[:,None,None]+t[None,None,:]
        piy=cy[:,None,None]+t[None,:,None]
        sample=data[np.clip(piy,0,Y-1),np.clip(pix,0,X-1)].copy()
        bad=(pix<0)|(pix>=X)|(piy<0)|(piy>=Y)
        sample[bad]=np.nan
        sy,sx=np.ogrid[-sidelength:sidelength+1,-sidelength:sidelength+1]
        bsample=sample[1]
        zone=np.hypot(sy+delta[1,1],sx+delta[1,0])
        r=dict(pid=row['pid'],id=row['expid'],path=row['path'],filter=row['filtercode'],bytes=len(compressed),
               sha256=sha256(compressed).hexdigest(),width=X,height=Y,wcs_s=err,x=x,y=y,
               B_edge=min(x+.5,y+.5,X-.5-x,Y-.5-y),n4=np.sum(np.isfinite(bsample[zone<4.])),
               missing4=np.sum(~np.isfinite(bsample[zone<4.])),xdet=det[1,0],ydet=det[1,1])
        for k in ('GAIN','SEEING','MAGZP','MAGZPUNC','MAGZPRMS','CLRCOEFF','SATURATE','ASTIRMS1','ASTIRMS2','PHOTIRMS','ZPAVG','CLRMED'):
            r[k]=H.get(k,'')
        assert all(np.isfinite(float(r[k]))for k in ('GAIN','MAGZP','SEEING','SATURATE'))
        assert 0.<float(r['GAIN'])<20.
        return r,sample,pos,det
def main(tag,lo,hi,level):
    d=rd(OUT/'plan.csv')[lo:hi]
    if level=='available':d=[r for r in d if (R/r['path']).exists()]
    assert d
    positions=propagated(d)
    meta=[];Y=[];pos=[];det=[]
    for r,g in zip(d,positions):
        z,y,p,dt=parse(r,g)
        Y.append(y.astype('f4'));pos.append(p);det.append(dt);meta.append(z)
    pack=OUT/(tag+'.npz')
    np.savez_compressed(pack,data=Y,pos=pos,det=det,sites=list(IDS),sid=list(IDS.values()),
               ids=[r['pid']for r in d],mjd=[float(r['obsjd'])-2400000.5 for r in d])
    save(OUT/(tag+'.csv'),meta)
    print(tag,len(meta),'zero',sum(z['n4']==0 for z in meta),'lost',sum(z['missing4']>0 for z in meta),
        'bytes',pack.stat().st_size,'min edge',min(z['B_edge']for z in meta),'max roundtrip',max(z['wcs_s']for z in meta))
if __name__=='__main__':
    main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]if len(sys.argv)>4 else 'all')
