"""Retrieve the archive products for the optional image and instrument checks.

Without a scope this lists counts only. The default numerical tests use the
small fitted data in Git and never call this script. Every received response
must match its recorded byte count and SHA-256 before use. Changed archive
responses are reported rather than silently replacing the reference data.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import tempfile
import time
from urllib.error import URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
HOSTS = {'irsa.ipac.caltech.edu', 'gea.esac.esa.int', 'dr18.sdss.org',
         'svo2.cab.inta-csic.es', 'anonftp.cosmos.esa.int'}
ANCILLARY = {
    'data/gaia/targets/J1249_phot.csv': 'J1249_phot.csv',
    'data/gaia/targets/J1249_ccd.csv': 'J1249_ccd.csv',
    'data/dr4_coefficients.zip': 'dr4_coefficients.zip',
    'data/aux/spectra/sdss.fits': 'sdss.fits',
    'data/filters/dr4.zip': 'filters/dr4.zip',
    **{'data/filters/ztf_'+b+'.xml': 'filters/ztf_'+b+'.xml' for b in 'gri'}
}


def rows(file):
    with (ROOT/'results'/file).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def plan():
    entries = rows('origins.csv')
    ledger = {r['file']: r for r in entries}
    if len(ledger) != len(entries):
        raise ValueError('Duplicate file in the provenance ledger')
    other = {out: ledger[key] for key, out in ANCILLARY.items()}
    cut = {Path(key).name: r for key, r in ledger.items()
           if re.fullmatch(r'data/ztf/cutouts/[0-9]{14}\.fits',key)
           and r['status'] == 'received'}
    red = {k for k,v in cut.items() if v['contrast']=='1'}
    green = {r['g_id']+'.fits' for r in rows('color_pairs.csv') if r['dataset']=='base'}
    if (len(cut),len(red),len(green)) != (604,63,24) or red & green or not green <= cut.keys():
        raise ValueError('Inconsistent ZTF image selection')
    blocks = {'ancillary':other}
    for b, keys in [('r',red),('g',green),('other',set(cut)-red-green)]:
        blocks['images_'+b+'.zip'] = {key:cut[key] for key in sorted(keys)}
    for block in blocks.values():
        for entry in block.values():
            url = urlsplit(entry['url'])
            if (entry['status']!='received' or url.scheme!='https' or url.netloc not in HOSTS
                    or not 0 < int(entry['bytes']) <= 2000000
                    or not re.fullmatch('[0-9a-f]{64}',entry['sha256'])):
                raise ValueError('Invalid receipt for '+entry['file'])
    return blocks


def validate(data, entry):
    if len(data) != int(entry['bytes']) or hashlib.sha256(data).hexdigest()!=entry['sha256']:
        raise ValueError('Different archive bytes for '+entry['file']+
                         '. Use an exact local copy or investigate the revised product.')
    return data


def save(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
    try:
        os.replace(tmp.name,path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def read_product(entry, local=None):
    # plan() permits only the literal ancillary paths and numeric FITS filenames.
    if local is not None:
        return validate((local/entry['file']).read_bytes(),entry)
    cache = ROOT/'tmp'/'receipts'/entry['sha256']
    if cache.is_file():
        return validate(cache.read_bytes(),entry)
    request = Request(entry['url'],headers={'User-Agent':'GaiaDR4-GW190521-reproduction/1.0'})
    for attempt in range(3):
        try:
            with urlopen(request,timeout=90) as src:
                if urlsplit(src.geturl()).scheme != 'https':
                    raise ValueError('Non-HTTPS redirect')
                value = validate(src.read(int(entry['bytes'])+1),entry)
            break
        except (OSError,URLError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)
    save(cache,value)
    return value


def verify_block(path, block):
    with zipfile.ZipFile(path) as z:
        if sorted(z.namelist()) != sorted(block):
            raise ValueError('Unexpected ZIP membership in '+path.name)
        for name, entry in block.items():
            validate(z.read(name),entry)


def materialize(scope, local=None, verify=False):
    blocks = plan()
    for name,entry in blocks.pop('ancillary').items():
        out = DATA/name
        if out.exists() or verify:
            validate(out.read_bytes(),entry)
        else:
            save(out,read_product(entry,local))
    print('Verified',len(ANCILLARY),'instrument and spectrum files',flush=True)
    if scope == 'ancillary':
        return
    for name, block in blocks.items():
        if name == 'images_other.zip' and scope != 'all':
            continue
        out = DATA/name
        if out.exists() or verify:
            verify_block(out,block)
        else:
            with tempfile.TemporaryDirectory(dir=DATA) as scratch:
                tmp = Path(scratch)/name
                with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
                    for i,(filename,entry) in enumerate(block.items(),start=1):
                        item = zipfile.ZipInfo(filename,(2026,12,30,0,0,0))
                        item.external_attr=0o100644 << 16
                        z.writestr(item,read_product(entry,local),
                                   compress_type=zipfile.ZIP_DEFLATED,compresslevel=5)
                        if i % 25 == 0:
                            print(name,i,'of',len(block),flush=True)
                verify_block(tmp,block)
                os.replace(tmp,out)
        print('Verified',len(block),'FITS files in',name,flush=True)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scope',choices=['plan','ancillary','contrast','all'],nargs='?',default='plan')
    g=p.add_mutually_exclusive_group()
    g.add_argument('--from-directory',type=Path,help='Offline mirror containing the data/ paths in origins.csv')
    g.add_argument('--verify',action='store_true',help='Verify existing inputs without fetching anything.')
    a=p.parse_args()
    if a.scope=='plan':
        for name,block in plan().items():
            print(name,len(block),'files',sum(int(r['bytes']) for r in block.values()),'bytes')
    else:
        materialize(a.scope,a.from_directory,a.verify)
