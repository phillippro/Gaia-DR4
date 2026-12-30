"""Stream ESO files. Record byte counts, hashes and per-HDU FITS checksums.
Write a decompressed scratch copy only when explicitly requested. Each FITS
data unit includes its fill bytes in the ESO pipeline data MD5 comparison.
"""
import argparse,csv,hashlib,io,math,os,re,shutil,subprocess,sys,fcntl
from pathlib import Path
from astropy.io import fits
import numpy as np
D=Path(__file__).resolve().parent
BASE=Path(os.environ.get('ESO_RUN',D/'work'))
def recipe(hd,suffix):
    return D/((hd+'_' if hd not in ['206','4747'] else '')+'recipe_'+suffix+'.csv')
def rows(fn):
    with open(fn,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def write(fn,ls):
    if not ls:return
    tmp=Path(str(fn)+'.writing_'+str(os.getpid()))
    with open(tmp,'x') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in ls for k in r)));w.writeheader();w.writerows(ls)
    tmp.replace(fn)
def record(fn,key,item,ordered=False):
    # Merging the compact journals while holding a lock permits reductions
    # on different dates to make progress at their own rate.
    with (BASE/'run'/('journal_'+Path(fn).stem+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        index={a[key]:a for a in rows(fn)} if fn.exists() else {}
        index[item[key]]=item
        if key=='id':
            # Per-file receipts are available to repair a legacy CSV if a
            # previous release of a worker finishes at the same time.
            root=BASE/'run'/'receipts'
            root.mkdir(exist_ok=True)
            write(root/(fn.stem+'_'+item[key]+'.csv'),[item])
        write(fn,sorted(index.values(),key=lambda r:r[key]) if ordered else list(index.values()))
def readblock(f,n,empty=False):
    b=f.read(n)
    if empty and not b:return None
    if len(b)!=n:raise ValueError('Short FITS record, %d instead of %d'%(len(b),n))
    return b
def word(b):return int(np.frombuffer(b,dtype='>u4').sum(dtype=np.uint64))
def fingerprint(p):
    m=hashlib.sha256()
    with open(p,'rb') as f:
        for a in iter(lambda:f.read(2097152),b''):m.update(a)
    return m.hexdigest()
def verify(f,name,out=None):
    data=hashlib.md5()
    tot=0;hd=0;chk=0;dat=0;main=None;sha=hashlib.sha256()
    def emit(b):
        nonlocal tot
        if out:out.write(b)
        tot+=len(b);sha.update(b)
    while True:
        h=readblock(f,2880,True)
        if not h:break
        while not any(h[i:i+8]==b'END     ' for i in range(len(h)-2880,len(h),80)):
            h+=readblock(f,2880)
            if len(h)>8000000:raise ValueError('No END card')
        hdr=fits.Header.fromstring(h)
        if main is None:
            main=hdr
            assert main['SIMPLE'] and main.get('ARCFILE',name+'.fits')==name+'.fits',(main.get('ARCFILE'),name)
        else:assert 'XTENSION' in hdr
        emit(h);hd+=1
        words=math.prod(hdr['NAXIS%d'%(i+1)] for i in range(hdr['NAXIS'])) if hdr['NAXIS'] else 0
        assert not hdr.get('GROUPS',False)
        n=(words+hdr.get('PCOUNT',0))*hdr.get('GCOUNT',1)*abs(hdr['BITPIX'])//8
        left=2880*((n+2879)//2880);s=0
        while left:
            b=readblock(f,min(left,2880000));data.update(b);emit(b)
            s+=word(b);left-=len(b)
        if 'DATASUM' in hdr:
            assert s%4294967295==int(hdr['DATASUM'])%4294967295,(name,hd,s,hdr['DATASUM'])
            dat+=1
        if 'CHECKSUM' in hdr:
            assert (s+word(h))%4294967295==0,(name,hd)
            chk+=1
    assert main is not None
    digest=data.hexdigest()
    md5=main.get('DATAMD5','')
    # Some public masters have revised content and retain a historical
    # pipeline MD5 card. Do not certify the historical digest as current.
    # Enforce archive checksums over every received HDU, including headers.
    assert hd==chk==dat and chk>1,(name,hd,chk,dat)
    return dict(hdu=hd,checksums=chk,datasums=dat,uncompressed=tot,fits_sha256=sha.hexdigest(),
        md5_data=digest,eso_datamd5=md5,legacy_match=int(md5.lower()==digest) if md5 else '',archive=main.get('ARCFILE'),mjd=main.get('MJD-OBS'),category=main.get('ESO PRO CATG',main.get('ESO DPR TYPE')))
def path_for(k):
    assert re.fullmatch(r'(?:GRAVI|M\.GRAVITY|CRIRE)\.[0-9T:.\-]+',k)
    return BASE/('cal' if k.startswith('M.') else 'raw')/(k+'.part')
def complete(p):
    h=p.with_suffix('.hdr')
    if not (p.is_file() and h.is_file()):return False
    sizes=re.findall(r'Content-Length:\s*(\d+)',h.read_text(),re.I)
    return bool(sizes) and p.stat().st_size==int(sizes[-1])
def check_one(k,p,output=None):
    if not complete(p):raise ValueError(k+' incomplete')
    row=dict(id=k,bytes=p.stat().st_size,source_sha256=fingerprint(p))
    out=open(output,'xb') if output else None
    try:
        with p.open('rb',buffering=0) as src:
            magic=src.read(2);src.seek(0)
            if magic in [b'\x1f\x9d',b'\x1f\x8b']:
                with subprocess.Popen(['gzip','-dc'],stdin=src,stdout=subprocess.PIPE) as proc:
                    try:row.update(verify(proc.stdout,k,out))
                    finally:proc.stdout.close()
                assert proc.returncode==0
            else:row.update(verify(src,k,out))
    finally:
        if out:out.close()
    return row
def inventory(suf):
    raw=rows(D/('science'+suf+'.csv'));cal=rows(D/('calibrations'+suf+'.csv'))
    return {r.get('raw',r.get('product')):r for r in cal+raw if r['category']!='DIAMETER_CAT'}
def scan(suf,ids,expand):
    inv=inventory(suf);log=D/('verified'+suf+'.csv')
    old={r['id']:r for r in rows(log)} if log.exists() else {}
    for k,r in inv.items():
        if ids and k not in ids:continue
        p=path_for(k)
        if not complete(p):continue
        fitsfile=p.with_suffix('.fits')
        out=fitsfile.with_suffix('.writing') if expand and not fitsfile.exists() else None
        if k in old and str(p.stat().st_size)==str(old[k]['bytes']) and not out:continue
        if out and (shutil.disk_usage(p.parent).free < 2.*p.stat().st_size+800e6):raise ValueError('Insufficient scratch')
        row=check_one(k,p,out)
        row.update(selector_bytes=r['bytes'],type=r['category'],url=r['access'])
        if k in old:assert old[k]['fits_sha256']==row['fits_sha256']
        if out:out.replace(fitsfile)
        old[k]=row;record(log,'id',row);print(row['id'],row['hdu'],row['checksums'],row['uncompressed'],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('target',choices=['206','4747','cd','206c','gl','72946','984','13724','190406','gqlup','b206','c206'])
    a.add_argument('ids',nargs='*')
    a.add_argument('--expand',action='store_true')
    ins=a.parse_args()
    scan(ins.target,ins.ids,ins.expand)
