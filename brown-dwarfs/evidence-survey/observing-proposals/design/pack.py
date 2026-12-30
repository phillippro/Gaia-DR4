"""Collect the four ready-to-read files and their editable inputs. No network."""
from common import *
from zipfile import ZipFile, ZIP_DEFLATED
import re
def bundle():
    entries=[D/name for name in ['README.md','METHODS.md','requirements.txt']]
    for sub in ['input','output/pdf','forms','results','science','design']:
        entries.extend(p for p in sorted((D/sub).iterdir())if p.is_file() and not p.name.startswith('.'))
    assert all(p.is_file()for p in entries)
    assert len([p for p in entries if p.suffix=='.pdf'])==7
    allowed=set(p.resolve()for p in entries)
    for p in entries:
        if p.suffix=='.md':
            for ref in re.findall(r'\[[^]]+\]\(([^)]+)\)',p.read_text()):
                if ref.startswith('https://'):continue
                assert (p.parent/ref).resolve()in allowed,(p,ref)
            assert p.read_text().count(chr(96))%2==0,p
        if p.suffix in ('.py','.md','.tex','.sh'):
            assert (str(Path.home())+'/') not in p.read_text(),p
    digest=D/'SHA256SUMS'
    digest.write_text(''.join(sig(f)+'  '+f.relative_to(D).as_posix()+'\n'for f in entries))
    zipout=D/'Exosatellite-proposals-20261230.zip'
    root='Exosatellite-proposals-20261230/'
    with ZipFile(zipout,'w',compression=ZIP_DEFLATED,compresslevel=6)as z:
        for p in entries+[digest]:z.write(p,root+str(p.relative_to(D)))
    with ZipFile(zipout)as z:
        assert len(z.namelist())==len(entries)+1 and z.testzip() is None
        for line in z.read(root+'SHA256SUMS').decode().splitlines():
            h,name=line.split('  ')
            assert hashlib.sha256(z.read(root+name)).hexdigest()==h
    print(len(entries),'files and one verification manifest in',zipout.name,'size',zipout.stat().st_size)
    (D/(zipout.name+'.sha256')).write_text(sig(zipout)+'  '+zipout.name+'\n')
if __name__=='__main__':bundle()
