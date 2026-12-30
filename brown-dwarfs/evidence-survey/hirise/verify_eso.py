"""Stream-check every archived detector HDU. Temporary data are kept out of the report."""
from frames import *
sys.path.insert(0,str(D.parent/'gravity'))
from verify_raw import check_one,complete,rows
def all_files():
    files={}
    for file in sorted(D.glob('*_info.csv'))+sorted(D.glob('aug*_geometry.csv')):
        for r in rows(file):
            tag=r['dp_id'];item=files.setdefault(tag,dict(sha=r['sha256'],uses=set()))
            assert item['sha']==r['sha256']
            item['uses'].add(file.stem)
    for extra in ['CRIRE.2025-09-11T02:38:32.886','CRIRE.2025-09-11T03:07:39.752']:
        files.setdefault(extra,dict(sha=None,uses={'short_reference'}))
    return files
def check():
    path=D/'raw_integrity.csv'
    r0={r['id']:r for r in rows(path)} if path.is_file() else {}
    for k,meta in sorted(all_files().items()):
        if k in r0:continue
        p=R/(k+'.part')
        assert complete(p),k
        row=check_one(k,p)
        if meta['sha']:assert row['source_sha256']==meta['sha']
        row.update(use='|'.join(sorted(meta['uses'])),url='https://dataportal.eso.org/dataPortal/file/'+k)
        r0[k]=row
        save(path,list(r0.values()));print(len(r0),k,row['hdu'],row['checksums'],flush=True)
if __name__=='__main__':check()
