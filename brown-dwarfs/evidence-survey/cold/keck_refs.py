"""Reduce the PypeIt 60k PCA atmosphere and BT-Settl/CIFIST VOTables to K."""
from select_list import *
import hashlib, numpy as np, gzip,sys
from astropy.io import fits
BASE=P/'nirspec'
TEL='https://s3-west.nrp-nautilus.io/pypeit/telluric/atm_grids/TellPCA_9300_55100_R60000.fits'
URL='https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=bt-settl-cifist&fid='
def subset_tel(path):
    f=path/'TellPCA.fits'
    with fits.open(f)as h:
        p=h[0].data;w=h[1].data;c=h[3].data
        print('atm',p.shape,c.shape,w[:2],w[-2:],np.diff(np.log(w)).mean()*299792.)
        ii=(w>18500.)&(w<26100.)
        assert ii.sum()>40000 and np.all(np.diff(w)>0.)
        v=p[:,ii].astype('f4')
        print('basis',v[:,::5000].round(4),h[2].data.shape,h[2].data.ravel()[:8],flush=True)
        np.savez_compressed(BASE/'atmosphere.npz',basis=v,wave=w[ii],bounds=h[2].data,coefs=c.astype('f4'))
        return dict(source=TEL,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),temp='',g='',n=ii.sum())
def subset_bt(path,t,fid,g):
    f=path/'BT'/f'bt{t}.vot.gz'
    if not f.is_file():return
    s=hashlib.sha256()
    with gzip.open(f,'rb') as r:
        head=r.read(12000);s.update(head)
        assert ('BT-Settl CIFIST model,teff:%d, logg:%s, meta:0'%(t,g)).encode() in head
        expr=re.compile(br'<TD>((?:19|2[012345])[0-9]{3}\.[0-9]+)</TD><TD>([^<]+)</TD>')
        raw=r.read();s.update(raw)
        assert b'</VOTABLE>'in raw[-160:]
        v=np.asarray(expr.findall(raw),dtype=float)
        print(t,v.shape,len(raw),np.median(np.diff(np.log(v[:,0])))*299792.,v[[0,-1]],flush=True)
        assert len(v)>40000 and (np.diff(v[:,0])>0.).all() and (v[:,1]>0.).all()
        np.savez_compressed(BASE/f'bt{t}.npz',wave=v[:,0],flux=v[:,1].astype('f4'))
    return dict(source=URL+str(fid),sha256=s.hexdigest(),temp=t,g=g,n=len(v))
def build(path):
    d=[subset_tel(path)]
    for t,i in [(1800,52),(1900,61),(1700,43),(3300,186),(2200,97),(2000,71),(3500,200)]:
        q=subset_bt(path,t,i,'4.5' if t<2000 else '5')
        if q:d.append(q)
    save(BASE/'references.csv',d)
if __name__=='__main__':build(Path(sys.argv[1]))
