"""Verify or refit all 604 science cutouts after running fetch_data.py all.

The three local ZIPs contain 63 r frames, 24 g frames and 517 other frames.
FITS payloads are identified by archive SHA-256, independent of ZIP metadata.
"""
from pathlib import Path
import argparse
from collections import Counter
from contextlib import redirect_stdout
import csv,hashlib,json,os,re,sys,tempfile,zipfile
P=Path(__file__).resolve().parents[1]
ZIPS=['images_r.zip','images_g.zip','images_other.zip']

def read(name):
    with (P/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def inventory():
    records=[r for r in read('results/origins.csv') if r['file'].startswith('data/ztf/cutouts/')]
    ledger={Path(r['file']).name:r for r in records}
    missing={n for n,r in ledger.items() if r['status']=='HTTP_404'}
    assert len(ledger)==len(records)==615 and len(missing)==11
    assert all(re.fullmatch(r'\d{14}\.fits',n) and r['file']=='data/ztf/cutouts/'+n for n,r in ledger.items())
    assert all(r['status']=='received' and r['sha256'] for n,r in ledger.items() if n not in missing)
    return {n:r for n,r in ledger.items() if n not in missing}

def checked(data,r):
    if len(data)!=int(r['bytes']) or hashlib.sha256(data).hexdigest()!=r['sha256']:
        raise ValueError('Input differs from archive receipt for '+r['file'])
    return data

def verify(directory=None):
    ledger=inventory()
    counts={}
    total=0
    for file in ZIPS:
        with zipfile.ZipFile(P/'data'/file) as z:
            counts[file]=len(z.namelist())
            for name in z.namelist():
                content=checked(z.read(name),ledger.pop(name))
                total+=len(content)
                if directory is not None:
                    with (directory/name).open('xb') as stream:stream.write(content)
    assert not ledger and list(counts.values())==[63,24,517]
    return dict(requests=615,received=604,unavailable=11,files=counts,uncompressed_bytes=total)

def run():
    import raw_ztf
    from phot import U
    (P/'tmp').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='all_ztf_',dir=P/'tmp') as scratch:
        report=verify(Path(scratch))
        with redirect_stdout(sys.stderr):
            out=raw_ztf.replay(Path(scratch),save=False)
    # Link the image-based measurements to *both* the extraction report and
    # to the actual event likelihood inputs, checking every retained epoch.
    used={r['id']:r for r in read('data/forced.csv') if r['is_gaia']=='0'}
    earlier={r['id']:r for r in read('results/raw_all.csv')}
    assert len(out)==len(used)==len(earlier)==491
    assert set(used)==set(earlier)=={r['id'] for r in out}
    report['quality']=dict(Counter(r['quality'] for r in read('data/reduction_forced.csv')))
    report['retained_by_band']=dict(Counter(r['band'] for r in out))
    assert report['retained_by_band']=={'g':229,'r':230,'i':32}
    deviations={k:0. for k in ['fit_ujy','err_ujy','time_s','earlier_ujy','earlier_err_ujy','earlier_time_s']}
    for r in out:
        q=used[r['id']]; v=earlier[r['id']]
        assert q['band']==v['band']==r['band']
        values=[r['flux']-U*float(q['value']), r['se']-U*float(q['quoted_e']),
            86400.*(r['day']-float(q['t'])),r['flux']-float(v['flux']),r['se']-float(v['se']),
            86400.*(r['day']-float(v['day']))]
        for name,delta,limit in zip(deviations,values,[.02,.01,.1]*2):
            assert abs(delta)<limit,(name,r['id'],delta)
            deviations[name]=max(deviations[name],abs(delta))
    report['max_absolute_differences']=deviations
    report['r_contrast_ujy']=sum(r['w']*r['flux'] for r in out)
    assert abs(report['r_contrast_ujy']-float(read('results/contrasts.csv')[0]['delta']))<.04
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify',action='store_true',help='Check every digest without fitting the images.')
    a=p.parse_args()
    print(json.dumps(verify() if a.verify else run(), indent=2, sort_keys=True))
