"""MAST K2 and TESS for USco 1610. Validate the shared detector measurements."""
from select_list import *
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import hashlib,sys,subprocess
K=P/'upper'
PRF='https://archive.stsci.edu/missions/kepler/fpc/prf/kplr19.4_2011265_prf.fits'
CAOM='https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='
def rawcheck(f,h):
    info=h.fileinfo()
    with open(f,'rb')as r:
        r.seek(info['hdrLoc'])
        n=info['datLoc']-info['hdrLoc']+info['datSpan']
        d=r.read(n)
    assert len(d)==n and n%2880==0
    v=int(np.frombuffer(d,dtype='>u4').sum(dtype=np.uint64))
    while v>0xffffffff:v=(v&0xffffffff)+(v>>32)
    return int(v==0xffffffff)
def acquire(root):
    urls=[r['access_url']for r in rd(D/'surveys/us_kepler.csv')if '.fits'in r['access_url']and r['access_url'].startswith('https://')]
    assert len(urls)==5
    dest={}
    m=[]
    for url in urls+[PRF]:
        name=url.split('/')[-1]
        p=root/name
        if not p.exists():subprocess.run(['curl','-fLsS','--retry','2',url,'-o',str(p)],check=True)
        with fits.open(p)as r:
            # The TESS file has CHECKSUM without DATASUM. Verify the sum
            # of every byte of each full HDU directly in that case.
            good=[rawcheck(p,q) if 'DATASUM'not in q.header else q.verify_checksum()for q in r]
            assert 0 not in good
            m.append(dict(name=name,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size,
                checks=sum(x==1 for x in good),hdu=len(r)))
        if 'kplr'in name:key='prf'
        elif 'tess'in name:key='tess'
        else:key=('A'if '137430'in name else 'B')+('cube'if 'targ'in name else 'lc')
        dest[key]=p
    f=K/'space.csv'
    if f.exists():
        assert rd(f)==[{k:str(j)for k,j in r.items()}for r in m]
    else:save(f,m)
    return dest
def read(path):
    with fits.open(path)as h:
        d=h[1].data;tab={k:d[k].copy()for k in d.names if k in ('TIME','TIMECORR','CADENCENO','SAP_FLUX','PDCSAP_FLUX','SAP_QUALITY',
           'QUALITY','FLUX','FLUX_ERR','POS_CORR1','POS_CORR2','MOM_CENTR1','MOM_CENTR2','SAP_FLUX_ERR','PDCSAP_FLUX_ERR')}
        tab['ap']=h[2].data.copy();tab['header']=h[2].header
        tab['ref']=h[1].header.get('BJDREFI')
        tab['med']=h[0].header.get('KEPMAG',h[0].header.get('TESSMAG'))
        return tab
def prf(p):
    with fits.open(p)as f:
        arr=[];x=[]
        for q in f[1:]:
            h=q.header
            assert abs(h['CDELT1P']-.02)<1.e-6 and abs(h['CDELT2P']-.02)<1.e-6
            arr.append(q.data.astype(float)/q.data.sum()/.02**2)
            x.append([h['CRVAL1P'],h['CRVAL2P']])
        m=np.array([594.5,904.5,1.])
        u=[1,2,4]  # adjacent corners and centre of the module channel.
        w=np.linalg.solve(np.c_[np.array(x)[u],np.ones(3)].T,m)
        assert (w>0).all()and abs(sum(w)-1)<1.e-10
        z=np.stack(arr)
        pr=w@z[u].reshape(3,-1)
        dest=K/'psf.npz'
        np.savez_compressed(dest,axis=(np.arange(550)-274.5)/50.,tri=pr.reshape(550,550).astype('f4'),
                 centre=z[4].astype('f4'),w=w,points=x)
    print('prf',w)
def build(paths):
    a=read(paths['Acube']);b=read(paths['Bcube'])
    assert np.array_equal(a['CADENCENO'],b['CADENCENO'])
    shared={}
    for key in ('FLUX','FLUX_ERR'):
        x=a[key][:,3:,1:];y=b[key][:,:8,:]
        both=np.isfinite(x+y)
        assert (x[both]==y[both]).all()
        shared[key]=both.sum()
    n=len(x);t=a['TIME'];err=np.nanmax(abs(t-b['TIME']))
    assert err<1.e-6
    g=lambda d:np.array([d['header']['CRVAL1P'],d['header']['CRVAL2P']])
    assert (g(b)-g(a)==[1,3]).all()
    # The PRF footprint is broad. Both targets are contained in the
    # A cutout, and all pixels in B's optimal aperture occur in A's file.
    maska=(a['ap']&2)>0;maskb=np.zeros_like(maska)
    maskb[3:,1:]=(b['ap'][:8]&2)>0
    assert maskb.sum()==np.sum((b['ap']&2)>0)
    POS=np.array([a['POS_CORR1'],a['POS_CORR2']]).T
    W=WCS(a['header'])
    A=np.array([a['header']['CRPIX1'],a['header']['CRPIX2']])-1.
    # Rotate the expected separation using local CD, in pixels. The
    # origin of each window is a fit parameter. Do not trust the EPIC
    # magnitudes as the contrast of this resolved pair.
    EN=np.array([5342.3,-2329.5])
    delta=np.linalg.solve(W.pixel_scale_matrix,EN/3.6e6)
    print('sep',A,delta,'EPIC B offset',np.array([b['header']['CRPIX1'],b['header']['CRPIX2']])-1.+g(b)-g(a)-A)
    yy,xx=np.indices(maska.shape)
    inside=(xx>=1)&(xx<=10)&(yy>=2)&(yy<=9)
    assert np.all(inside[maska|maskb])
    X=a['FLUX'][:,inside];E=a['FLUX_ERR'][:,inside]
    use=np.isfinite(t)&np.isfinite(X+E).all(1)&(E>0.).all(1)
    good=(a['QUALITY']==0)&(b['QUALITY']==0)&np.isfinite(POS.sum(axis=1))
    extra=((a['QUALITY']&~16384)==0)&((b['QUALITY']&~16384)==0)
    q=use&extra
    out=dict(x=xx[inside],y=yy[inside],A=A,delta=delta,t=t[q],pos=POS[q],F=X[q].astype('f4'),sd=E[q].astype('f4'),
        mA=maska[inside],mB=maskb[inside],good=good[q],cad=a['CADENCENO'][q],qa=a['QUALITY'][q],qb=b['QUALITY'][q])
    np.savez_compressed(K/'frames.npz',**out)
    d=dict(n=n,overlap=shared['FLUX'],errs=shared['FLUX_ERR'],seconds=86400.*err,
          kA=a['med'],kB=b['med'],nA=maska.sum(),nB=maskb.sum(),common=(maska&maskb).sum(),
          core=int((q&good).sum()),extra=q.sum(),Ax=A[0],Ay=A[1],dx=delta[0],dy=delta[1])
    save(K/'overlap.csv',[d]);print(d)
    data={};index=[]
    for k in ('Alc','Blc','tess'):
        r=read(paths[k])
        if k!='tess':assert np.array_equal(r['CADENCENO'],a['CADENCENO'])
        for name,key in [('t','TIME'),('sap','SAP_FLUX'),('pdc','PDCSAP_FLUX'),('sd','SAP_FLUX_ERR'),
             ('err','PDCSAP_FLUX_ERR'),('cad','CADENCENO'),('q','QUALITY' if k=='tess'else 'SAP_QUALITY'),
             ('x','MOM_CENTR1'),('y','MOM_CENTR2')]:
            data[k+name]=r[key]
        index.append(dict(label=k,file=paths[k].name,n=len(r['TIME']),bjd=r['ref'],mag=r['med'],medSAP=np.nanmedian(r['SAP_FLUX']),
                     medPDC=np.nanmedian(r['PDCSAP_FLUX'])))
        if k!='tess':
            m=maska if k=='Alc'else maskb
            dif=a['FLUX'][q][:,m].sum(1)-r['SAP_FLUX'][q]
            print(k,'aperture minus SAP',np.nanpercentile(dif,[1,50,99]))
    save(K/'series.csv',index);np.savez_compressed(K/'apertures.npz',**data)
if __name__=='__main__':
    K.mkdir(exist_ok=True)
    src=acquire(Path(sys.argv[1]));prf(src['prf']);build(src)
