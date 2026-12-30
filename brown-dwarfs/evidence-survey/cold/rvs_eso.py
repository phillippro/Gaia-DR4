"""Select ESO CCF products by their parent 1D spectra for host-star RV checks."""
from select_list import *
from concurrent.futures import ThreadPoolExecutor
import hashlib, shutil, subprocess, sys
from xml.etree import ElementTree as et
SRC=D/'surveys'
D0=P/'esovel'
E='https://dataportal.eso.org/dataPortal/file/'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def get(u,d,size=0):
    if d.is_file()and d.stat().st_size>0:
        if not size or d.stat().st_size==size:return d
    assert u.startswith(('https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?ADP.',E+'ADP.')),u
    d.parent.mkdir(exist_ok=True,parents=True)
    if shutil.disk_usage(d.parent).free < 1.1e9:raise OSError('low space')
    tmp=d.parent/(d.name+'.part')
    subprocess.run(['curl','-fLsS','--max-time','95','--retry','2','--connect-timeout','12','-o',str(tmp),u],check=True)
    if size:assert tmp.stat().st_size==size,(u,tmp.stat().st_size,size)
    tmp.rename(d)
    return d
def read(p):
    tr=et.parse(p);names=[n.attrib['name']for n in tr.findall('.//{*}FIELD')]
    for row in tr.findall('.//{*}TR'):
        yield dict(zip(names,[v.text or '' for v in row.findall('{*}TD')]))
def eso():
    x={}
    for f in sorted(SRC.glob('esoW[AL]?.csv')):
        for r in rd(f):
            k=r['access_url'];assert k not in x or x[k]==r
            x[k]=r
    return list(x.values())
def selected():
    out=[]
    release={a['dp_id']:a['obs_release_date'] for a in rd(SRC/'wrel.csv')}
    for r in eso():
        instr=r['instrument_name'];name=r['target_name']
        k={'HIP54597':'w14','HD8291':'w07','HIP--6407':'w07','GJ618.1':'w25','EPIC211432321':'w32'}.get(name)
        if not k or instr not in ['NIRPS','ESPRESSO','HARPS']:continue
        lab=r['access_url'].split('?')[-1]
        if release[lab]>'2026-12-27T13:47:00Z':continue
        out.append(dict(key=k,parent=lab,released=release[lab],**r))
    return sorted(out,key=lambda r:(r['key'],r['instrument_name'],r['t_min']))
def withheld(url):
    return any(a['url']==url for a in rd(D0/'restricted.csv'))
def one(r):
    k=r['parent']
    url=r['access_url']
    p=get(url,SRC/'datalink'/(k+'.xml'))
    m=list(read(p))
    assert m and all(a['ID'].endswith(k)for a in m)
    b=[a for a in m if a['eso_category']=='ANCILLARY.CCF']
    assert len(b)<=2
    out=dict(**r,xmlHash=sha(p),CCF='',rawHash='',rawSize='',orig='',tar='',tot='',tarSize='',cat='')
    for a in m:
        if a['eso_category']=='ANCILLARY.HARPSTAR' or 'HARP' in a['eso_origfile']and a['eso_origfile'].endswith('.tar'):
            out.update(tar=a['access_url'],tarSize=a['content_length'])
        if a['semantics']=='#this':out.update(tot=a['content_length'])
        if a['eso_origfile'].startswith('HARPS_RVCAT'):out.update(cat=a['access_url'])
    rows=[]
    if not b:return [dict(**out,variant='none')]
    for a in sorted(b,key=lambda b:b['eso_origfile']):
        u=a['access_url']
        assert u.startswith(E+'ADP.')and int(a['content_length'])<5e6
        if withheld(u):
            rows.append(dict(**out,variant='restricted_'+('tell'if 'TELL'in a['eso_origfile']else 'plain')))
            continue
        path=get(u,SRC/'ccf'/(u.split('/')[-1]+'.fits'),int(a['content_length']))
        assert path.read_bytes()[:8]==b'SIMPLE  '
        typ='tell'if 'TELL' in a['eso_origfile']else 'plain'
        out.update(CCF=u,rawSize=path.stat().st_size,orig=a['eso_origfile'],rawHash=sha(path))
        rows.append(dict(**out,variant=typ))
    assert len({a['variant']for a in rows})==len(b)
    return rows
def main():
    D0.mkdir(exist_ok=True)
    X=selected();kind=sys.argv[1]if len(sys.argv)>1 else 'all'
    if kind=='ccf':X=[r for r in X if r['instrument_name']!='HARPS']
    if kind=='harps':X=[r for r in X if r['instrument_name']=='HARPS']
    if kind=='late':
        known={r['adp_dpid']for r in rd(SRC/'hcatW.csv')}
        X=[r for r in X if r['instrument_name']=='HARPS'and r['parent']not in known]
    if kind=='few':X=[r for r in X if r['instrument_name']=='HARPS'and float(r['t_min'])>59000][:6]
    with ThreadPoolExecutor(max_workers=3)as pool:
        Y=[r for block in pool.map(one,X)for r in block]
    print('ok',len(Y))
    save(D0/f'manifest_{kind}.csv',Y)
if __name__=='__main__':main()
