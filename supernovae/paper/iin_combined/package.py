"""Assemble a self-contained author-review archive and check all members."""
from pathlib import Path
from hashlib import sha256
import zipfile
import subprocess
import sys
from build import ROOT,OUT,PDF

def package():
    subprocess.run([sys.executable,'-B','check.py'],cwd=ROOT,check=True)
    files=[ROOT/n for n in ('README.md','inventory.csv','main.tex','references.tex','aastex702.cls',
           'matched_bands.csv','requirements.txt','build.py','figures.py','check.py','collect.py','package.py')]
    files+=sorted((ROOT/'data').glob('*.csv'))+sorted((ROOT/'figures').glob('*.pdf'))+[OUT/PDF]
    assert len(files)==41
    manifest=ROOT/'SHA256SUMS'
    manifest.write_text(''.join(f'{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT)}\n' for p in files))
    target=OUT/'Type_IIn_combined_ApJL_source.zip'
    rel=lambda f:'iin_combined/'+f.relative_to(ROOT).as_posix()
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for f in files+[manifest]:
            z.write(f,rel(f))
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None
        assert all(z.read(rel(f))==f.read_bytes() for f in files+[manifest])
    print(target, target.stat().st_size, 'bytes')
if __name__=='__main__':package()
