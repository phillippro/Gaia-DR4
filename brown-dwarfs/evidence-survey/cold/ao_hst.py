"""Native-pixel Planetary Camera imaging of G 124-62 BC.

MAST CAOM release products only, one SCI image per detector at its
original sampling. Hold associated visit-wide mosaics out of the fit.
"""
from ao_get import *
ARCH='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'
LOG=A/'raw_w02pc.csv'
def images():
    obs=rd(OBS/'mast_0.csv')
    return [r for r in obs if r['instrument_name']=='WFPC2/PC'and '1441' in r['target_name']
            and r['obs_id'].startswith('u')and r['dataproduct_type']=='image']
def entry(data):
    row,d,cmd,info=data
    name=row['obs_id']+'_c0m.fits'
    path=d/name
    url=ARCH+name
    if cmd=='get'and not path.exists():
        if shutil.disk_usage(d).free<1.2e9:raise OSError('Low disk')
        tmp=path.with_suffix('.part')
        subprocess.run(['curl','-LfsS','--connect-timeout','18','--retry','2','--max-time','180','-o',str(tmp),url],check=True)
        with tmp.open('rb')as f:assert f.read(8)==b'SIMPLE  '
        if name in info:assert sha(tmp)==info[name]['hash']
        tmp.rename(path)
    q=dict(key='w02pc',file=name,url=url,bytes=path.stat().st_size,hash=sha(path))
    if info:assert all(str(v)==info[name][k]for k,v in q.items())
    print(name,q['bytes'],flush=True)
    return q
def fetch(path,cmd):
    root=Path(path)/'nirc2'/'w02pc';root.mkdir(exist_ok=True,parents=True)
    assert cmd in ('get','verify')
    prev={v['file']:v for v in rd(LOG)}if LOG.exists()else {}
    a=images();assert len(a)==26
    if cmd=='verify':assert len(prev)==len(a)
    with ThreadPoolExecutor(max_workers=3)as pool:
        entries=list(pool.map(entry,[(q,root,cmd,prev)for q in a]))
    if not prev:save(LOG,entries,list(entries[0]))
if __name__=='__main__':fetch(*sys.argv[1:3])
