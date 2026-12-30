"""Build H-band templates from the Spanish Virtual Observatory. Tabulated nm, without an assumed physical zero point.
Keep just the working interval. Capture checksums only at initial ingest.
"""
from pathlib import Path
import os,re,sys,csv,hashlib
import numpy as np
from disjoint import save,D
URL='https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=bt-settl-cifist&fid='
def convert():
    root=Path(os.environ.get('BD_BT','bt'))
    rows=[];spec={}
    for T,fid in [(1800,52),(1700,43),(1900,61)]:
        p=root/('bt%d.vot'%T)
        if not p.exists():
            print("curl -fL --compressed -o "+str(p)+" '"+URL+str(fid)+"'")
            continue
        with p.open('rb') as f:
            head=f.read(10000)
            assert ('BT-Settl CIFIST model,teff:%d, logg:4.5, meta:0'%T).encode() in head
            assert b'ANGSTROM' in head and b'ERG/CM2/S/A' in head
            f.seek(0)
            raw=f.read()
        # Work directly with the tabulated decimal places, for repeatability.
        assert b'</VOTABLE>' in raw[-128:]
        pairs=re.findall(br'<TD>(1[4-8][0-9]{3}\.[0-9]+)</TD><TD>([^<]+)</TD>',raw)
        x=np.asarray(pairs,float)
        x[:,0]/=10.
        assert len(x)>50000 and (np.diff(x[:,0])>0).all() and (x[:,1]>0).all()
        print(T,x.shape,x[:,0].min(),x[:,0].max(),flush=True)
        spec[str(T)]=x
        rows.append(dict(url=URL+str(fid),temperature=T,log_g=4.5,metal=0,n=len(x),file=p.name,
            sha256=hashlib.sha256(raw).hexdigest(),nm_flux_hash=hashlib.sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()))
    if len(rows)!=3:raise SystemExit('provide all three spectra in BD_BT')
    path=D/'svo.csv'
    if '--capture' in sys.argv:
        assert not path.exists()
        save('svo.csv',rows)
    else:
        for a,b in zip(rows,csv.DictReader(open(path))):
            assert a['nm_flux_hash']==b['nm_flux_hash'] and a['url']==b['url']
    np.savez_compressed(D/'cifist_h.npz',**spec)
if __name__=='__main__':convert()
