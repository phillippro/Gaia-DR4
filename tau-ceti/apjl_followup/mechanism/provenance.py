"""Collect only the input files and exact archive requests for the AL study."""
import csv,hashlib,json,sys
from pathlib import Path
from urllib.parse import urlencode
from windows import M,ROOT,DATA,CACHE,records,url
TOP=ROOT.parent
LEDGER=M/'inputs.json'
def checksum(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for piece in iter(lambda:f.read(1024**2),b''):h.update(piece)
    return h.hexdigest()
def register():
    from external import primary_url
    older=json.loads((ROOT/'sources.json').read_text())['files']
    ext=json.loads((ROOT/'magnitude_extension/sources.json').read_text())['files']
    files={}
    def add(p,cat,acquisition=None,known=None):
        path=p.relative_to(TOP).as_posix()
        s=checksum(p)
        size=p.stat().st_size
        assert path not in files
        info=dict(sha256=s,bytes=size,category=cat)
        if acquisition:info['url']=acquisition
        if known:
            assert known['sha256']==s and known['bytes']==size
            info['url']=known['url']
        files[path]=info
    for name in ['field_coverage','field_measurements','field_frame','orbits','tau_ccd','named_astrometry','ccd_diagnostics','epoch_provenance']:
        add(ROOT/'out'/(name+'.tsv'),'reference reduction or sample frame')
    for name in ['field_stars','field_roster','pairs']:
        add(ROOT/'magnitude_extension/data'/(name+'.tsv'),'reference reduction or sample frame')
    pilots=[r['source_id'] for r in records(ROOT/'out/orbits.tsv')[:8]]
    for j,s in enumerate(pilots):
        f=TOP/'independent_validation/mirror/esa_tau.csv' if j==0 else TOP/('validation/work' if j<5 else 'validation/work/bright')/(s+'.csv')
        add(f,'case epoch astrometry',url([s]).replace('EPOCH_IMAGE','EPOCH_ASTROMETRY'))
    packets={r['batch'] for r in records(ROOT/'out/field_coverage.tsv') if r['status']=='ok'}
    for f in sorted(packets|{'image_'+s+'.raw' for s in pilots}|{'bright6.csv','rvflags.csv'}):
        add(ROOT/'raw'/f,'field astrometry, catalog or case images',known=older['raw/'+f])
    packets={r['packet'] for r in records(ROOT/'magnitude_extension/data/field_stars.tsv') if r['band']=='6' and r['status']=='ok'}
    for f in sorted(packets):
        add(ROOT/'magnitude_extension/raw'/f,'control astrometry',known=ext['raw/'+f])
    for f in [ROOT/'orbit_check.py',ROOT/'requirements.txt',TOP/'independent_validation/epoch/data.py']:
        add(f,'inherited code or software versions')
    for f,info in json.loads((M/'images.json').read_text()).items():
        add(CACHE/(f+'.csv.gz'),'new epoch images',info['url'])
    add(M/'raw/primary.csv','primary flags and diagnostics',primary_url())
    add(M/'raw/comparison.csv.gz','comparison astrometry assembled from prior packets, see comparison_sources.tsv')
    for f in ['fresh.json','comparison_sources.tsv']:add(DATA/f,'input provenance')
    for f,link in json.loads((DATA/'fresh.json').read_text()).items():
        add(M/'raw'/(f+'.csv'),'new comparison astrometry',link)
    from reserve import reserve
    add(DATA/'reserve.json','additional validation requests')
    for f,link in reserve()[1].items():
        add(M/'raw'/(f+'.csv'),'additional held-out astrometry at G=4 to 5',link)
    data={'date_of_followup':'2026-12-28','collection':'ESA Gaia Archive DR4','root':'tau-ceti',
        'description':'Exact file hashes for the input snapshot. Legacy inputs were acquired in the earlier analysis. '
          'Per-source URLs for the eight cases are equivalent retrievals. The 313-star table preserves the original '
          'CSV records in source and transit order. See data/comparison_sources.tsv for source hashes and URLs. '
          'The image digest independent of CSV row order is in images.json.',
        'files':dict(sorted(files.items()))}
    LEDGER.write_text(json.dumps(data,indent=2)+'\n')
def verify():
    f=json.loads(LEDGER.read_text())['files']
    for name,info in f.items():
        assert not name.startswith('/') and '..' not in Path(name).parts
        p=TOP/name
        assert p.is_file() and p.stat().st_size==info['bytes'] and checksum(p)==info['sha256'],name
        if 'url' in info:assert info['url'].startswith('https://')
    print('Verified',len(f),'input files, totaling',sum(i['bytes'] for i in f.values()),'bytes.')
if __name__=='__main__':
    if '--freeze' in sys.argv:register()
    verify()
