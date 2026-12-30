"""Reproducible KOA detector frames, kept in local scratch."""
from select_list import *
import hashlib,subprocess,sys,shutil
from concurrent.futures import ThreadPoolExecutor
from archive import sha
OBS=D/'surveys'
BASE='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand='
A=P/'ao'
KEY={'w02':['+DE1441-0945','tt380'],'w05':['+HIP_2397_B'],'w07':['PS1-412-881'],'w16':['P1_PYC_J12195+0'],
     'w25':['GJ 618.1B','gj 618.1b','+GJ 618.1B'],'w34':['USco161031.9','star','0701-0330789','UScoJ161031.9']}
def catalog(k):
    d=[r for r in rd(OBS/'nirc2Details.csv') if r['object']in KEY['w02' if k=='w02w' else k]]
    if k in ('w02','w02w'):
        cam='narrow'if k=='w02'else 'wide'
        return [r for r in d if r['camname']==cam]
    return d
def files(k,root):
    out=Path(root)/'nirc2'/k
    out.mkdir(exist_ok=True,parents=True)
    return [(r,out/r['koaid'])for r in sorted(catalog(k),key=lambda x:x['koaid'])]
def get(item):
    row,path=item
    assert row['filehand'].startswith('/koadata')and row['filehand'].endswith(row['koaid'])
    url=BASE+row['filehand']
    s=path.with_suffix('.part')
    if not path.is_file():
        if shutil.disk_usage(path.parent).free<950.e6:raise OSError('Scratch space is low')
        subprocess.run(['curl','-LfsS','--connect-timeout','15','--retry','2','--max-time','150',url,'-o',str(s)],check=True)
        with s.open('rb')as f:assert f.read(8)==b'SIMPLE  ',s
        s.rename(path)
    with path.open('rb')as f:assert f.read(8)==b'SIMPLE  '
    out=dict(key=path.parent.name,file=path.name,url=url,bytes=path.stat().st_size,hash=sha(path))
    print(path.name,out['bytes'],out['hash'][:12],flush=True)
    return out
def main():
    root=Path(sys.argv[1])
    A.mkdir(exist_ok=True)
    for k in sys.argv[2:]:
        f=files(k,root)
        with ThreadPoolExecutor(max_workers=2)as pool:d=list(pool.map(get,f))
        name=A/f'raw_{k}.csv'
        if name.is_file():
            assert rd(name)==[{n:str(a)for n,a in r.items()}for r in d]
        else:save(name,d)
        print(k,len(d),sum(r['bytes']for r in d),flush=True)
if __name__=='__main__':main()
