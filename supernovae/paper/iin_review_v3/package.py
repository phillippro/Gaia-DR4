"""Create the small editable Letter and the full, offline collaboration archive."""
from hashlib import sha256
from pathlib import Path
import csv
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from build import PDF

ROOT=Path(__file__).resolve().parent
PREFIX='SN2015da_SN2017hcc_v3'
OUT=ROOT/'output'
LETTER=OUT/'pdf'/PDF
SOURCE=OUT/'pdf'/(PREFIX+'_source.zip')
FULL=OUT/(PREFIX+'_analysis.zip')
STAMP=(2026,12,30,0,0,0)

def pack(path, files, base=''):
    files=sorted(set(files))
    expected={base+f.relative_to(ROOT).as_posix():f for f in files}
    path.parent.mkdir(exist_ok=True,parents=True)
    draft=path.with_suffix('.zip.tmp')
    with ZipFile(draft,'w',compression=ZIP_DEFLATED,compresslevel=6) as archive:
        for name,f in expected.items():
            assert f.is_file() and not f.is_symlink()
            assert 'tmp' not in Path(name).parts and '..' not in Path(name).parts
            info=ZipInfo(name,STAMP)
            info.external_attr=0o100644<<16
            archive.writestr(info, f.read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=6)
    with ZipFile(draft) as archive:
        assert archive.testzip() is None
        assert sorted(archive.namelist())==sorted(expected)
        for name,f in expected.items():
            assert archive.read(name)==f.read_bytes(),name
    draft.replace(path)
    print('Verified',path.relative_to(ROOT),len(files),'files,',path.stat().st_size,'bytes')

def main():
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled.')
    for tool in ['check.py','verify.py','build.py']:
        subprocess.run([sys.executable,'-B',tool],cwd=ROOT,check=True)
    figures=[ROOT/'figures'/(k+'.pdf') for k in ['optical','echo','dust','mixtures']]
    small=[ROOT/f for f in ['main.tex','references.tex','aastex702.cls','build.py','EDITING.md']]
    pack(SOURCE,small+figures)
    with (ROOT/'sources.csv').open() as f:
        inputs=[ROOT/'data'/r['file'] for r in csv.DictReader(f)]
    outputs=sorted((ROOT/'results').glob('*.csv'))
    assert len(inputs)==64 and len(outputs)==57
    files=small+figures+inputs+outputs+[LETTER,SOURCE]
    files+=[ROOT/f for f in ['README.md','REVISIONS.md','sources.csv','inventory.csv',
                           'matched_bands.csv','requirements.txt','.gitignore',
                           'provenance/fontlist-v390.json']]
    files+=sorted(ROOT.glob('*.py'))
    files=sorted(set(files))
    manifest=ROOT/'SHA256SUMS'
    manifest.write_text(''.join(f'{sha256(f.read_bytes()).hexdigest()}  {f.relative_to(ROOT).as_posix()}\n'
                               for f in files),encoding='utf-8')
    pack(FULL,files+[manifest],base='iin_review_v3/')

if __name__=='__main__':
    main()
