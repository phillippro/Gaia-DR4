"""Release verified auxiliaries in the dedicated replay scratch area.

The science result and all provenance remain. Only the recipe-created
dual-sky intermediate and unneeded cached copies of public master files are
eligible. A hash mismatch stops the operation. Use --release to apply.
"""
from replay import *
from astropy.io import fits
import csv
def selection():
    b=BASE.resolve()
    assert b.name=='eso_work' and b.parent.name.startswith('bd-evidence-')
    complete=set()
    for a in rows(D/'integration_checks.csv'):
        tag=a['hd'];i=int(a['ix'])
        p=b/'run'/a['label']/'gravity_vis_dualsky_0.fits'
        if p.is_file():
            assert p.resolve()==p and verified(tag,i)
            with fits.open(p,memmap=False) as h:
                assert len(h)>1 and 'SKY' in str(h[0].header.get('ESO PRO CATG',''))
                for f in h:
                    if 'CHECKSUM' in f.header:assert f.verify_checksum()==1
            yield p,'reduced_sky',fingerprint(p)
        complete.add((tag,a['raw']))
    need=set()
    for f in D.glob('*recipe_masters.csv'):
        for r in rows(f):
            if not r.get('selected'):continue
            if not any(r['raw']==q for _,q in complete):need.add(r['selected'])
    for tag in ('206','206c','4747','cd','gl','c206'):
        inv=rows(D/('verified'+tag+'.csv'))
        finished={r['raw'] for r in rows(recipe(tag,'associations')) if r['hd']==tag}
        if not finished.issubset({k for t,k in complete if t==tag}):continue
        for a in inv:
            k=a['id']
            if k in need or not k.startswith('M.GRAVITY.'):continue
            p=path_for(k)
            assert p.parent.resolve()==b/'cal'
            for f,t in [(p,'source_sha256'),(p.with_suffix('.fits'),'fits_sha256')]:
                if not f.is_file():continue
                assert not f.is_symlink() and fingerprint(f)==a[t]
                yield f,'completed_calibration',a[t]
def clean(apply=False):
    b=BASE.resolve();start=shutil.disk_usage(b).free
    files={p:(kind,z) for p,kind,z in selection()}
    print(len(files),sum(p.stat().st_size for p in files),flush=True)
    if not apply:return
    with open(b/'recovered.csv','a') as f:
        writer=csv.writer(f)
        for p,(kind,z) in files.items():
            assert p.is_file() and not p.is_symlink() and fingerprint(p)==z
            writer.writerow([p.relative_to(b),kind,z,p.stat().st_size]);f.flush()
            p.unlink()
    print('bytes change',shutil.disk_usage(b).free-start,flush=True)
if __name__=='__main__':clean('--release' in sys.argv)
