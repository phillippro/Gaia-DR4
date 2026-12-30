"""Verify or re-stage the public FITS inputs for the two detector experiments.

The project keeps retrieval strings, observatory identifiers, checksums,
reduced spectra and centroids. Large raw inputs can live in a scratch area.
"""
from select_list import *
import hashlib,sys,subprocess,os
from urllib.parse import quote
TBL=D/'surveys'
FITS=TBL/'retrieval.csv'
def sources(comp=False):
    for i,r in enumerate(rd(TBL/('comparison.csv' if comp else 'keck.csv')),76 if comp else 0):
        if i in (70,71):continue
        url='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='+r['filehand']
        yield dict(archive='KOA',file='levZ'+str(i),key=r['koaid'],url=url,purpose='NIRSPEC control' if comp else 'NIRSPEC')
    if comp:return
    for f,role in [('jw03670021001_02101_00001_mirimage_cal.fits','imager'),('jw03670036001_04102_00001_mirimage_cal.fits','slit check'),
       ('jw03670036001_02101_00001_mirimage_cal.fits','other filter'),('jw03670-o030_t011-s000000001_nirspec_clear-prism-s200a1-subs200a1_x1d.fits','spectral check')]:
        yield dict(archive='MAST',file=f,key=f,url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/'+f,purpose=role)
    for k in ('PSF','GDC'):
        f=f'STD{k}_MIRI_F1000W.fits'
        yield dict(archive='STScI',file=f,key=f,url=f'https://www.stsci.edu/~jayander/JWST1PASS/LIB/{k}s/STD{k}s/MIRI/'+f,purpose='astrometric calibration')
def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as z:
        for a in iter(lambda:z.read(1048576),b''):h.update(a)
    return h.hexdigest()
def process(what,root,comp):
    assert what in ('verify','get','seal')
    items=list(sources(comp));checks={}
    manifest=TBL/'retrieval_comparison.csv' if comp else FITS
    if what=='seal':
        assert not manifest.exists()
        q={r['name']:r['sha'] for p in (P/'nirspec').glob('nod[0-9]*.csv')for r in rd(p) if (int(r['i'])>=76)==comp}
        assert len(q)==(40 if comp else 74)
    else:
        checks={r['key']:r for r in rd(manifest)}
        assert set(checks)==set(r['key']for r in items)
    root.mkdir(parents=True,exist_ok=True)
    for r in items:
        p=root/r['file']
        if what=='get' and not p.exists():
            t=p.with_name(p.name+'.part')
            assert not t.exists() and not t.is_symlink()
            subprocess.run(['curl','-L','-fSs','--retry','2','--max-time','390','-o',str(t),r['url']],check=True)
            assert sha(t)==checks[r['key']]['sha256']
            t.rename(p)
        assert p.is_file() and not p.is_symlink()
        with p.open('rb')as f:assert f.read(8)==b'SIMPLE  '
        r.update(bytes=str(p.stat().st_size),sha256=sha(p))
        if what=='seal':
            if r['archive']=='KOA':assert q[r['key']]==r['sha256']
        else:assert r==checks[r['key']]
        print(r['file'],r['bytes'],r['sha256'][:10],flush=True)
    if what=='seal':save(manifest,items)
    print('verified',len(items),'files')
if __name__=='__main__':
    # Append 'comp' or 'primary' to run on just one manifest.
    task=sys.argv[1]
    if task in ('get','verify') or task.endswith('primary'):
        process(task.removesuffix('primary'),Path(sys.argv[2]),False)
    if task in ('get','verify') or task.endswith('comp'):
        process(task.removesuffix('comp'),Path(sys.argv[2]),True)
    if task=='seal':process(task,Path(sys.argv[2]),False)
    assert task in {v+s for v in ('get','verify','seal') for s in ('','primary','comp')}
