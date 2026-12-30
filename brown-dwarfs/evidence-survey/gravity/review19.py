"""Independent FITS validation of the internally generated calibration files.

Run after master creation, on these two specific nights only. Older versions
of the products list erroneously inferred HDU count from optional NEXTEND.
Count actual HDUs twice. Never alter the products or claimed historical hash.
"""
from pi_visit import R,S,read,sha,save
import sys,os
from master19 import digest
from verify_raw import verify
from astropy.io import fits
from pathlib import Path
def check(night):
    assert night in ['58681','58708']
    root=S/'sets'/('legacy_'+night);out=root/'gravity'
    table=read(out/'generated.csv');assert len(table)==7
    vals=[]
    for r in table:
        f=root/'eso_work'/r['filename']
        assert sha(f)==r['fits_sha256']
        md,checks,n=digest(f)
        assert md==r['md5_data'] and checks==int(r['checksums'])
        h=fits.getheader(f)
        name=h.get('ARCFILE',f.name)
        assert name.endswith('.fits')
        with open(f,'rb') as fp:z=verify(fp,name[:-5])
        assert z['hdu']==n==checks and z['md5_data']==md and z['fits_sha256']==r['fits_sha256']
        vals.append(dict(**r,hdu_original=r['hdu'],audited=1))
        vals[-1]['hdu']=n
        print(r['id'],n,md,z['legacy_match'],flush=True)
    save(out/'verified_generated.csv',vals)
for n in sys.argv[1:]:check(n)

