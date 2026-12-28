#!/usr/bin/env python3
"""Produce the editable analytical supplement, including only files used by TeX."""
from pathlib import Path
import argparse
import hashlib
import os
import shutil
import subprocess
import tempfile
import sys
import zipfile
from reproduce import ROOT,TMP

README="""Why Bright Stars Can Show Spurious Annual Orbits in Gaia DR4
Supporting analysis, 28 December 2026, working draft for author review

From the extracted folder run pdflatex Evidence.tex three times. Use a full
TeX Live distribution. The source uses the article class, Latin Modern,
booktabs, hyperref and the other standard packages listed in Evidence.tex.
Preserve the tables and figures subdirectories. No network access, Python,
AAS class or external bibliography step is needed to compile the document.

The input TeX files include generated tables. To repeat the analyses, use
the separate full analysis archive. Script and result names in the text
are paths in that archive relative to tau-ceti/apjl_followup.
"""
def compile_at(path,passes):
    env=os.environ.copy()
    for key in ['TEXINPUTS','BSTINPUTS','BIBINPUTS','TEXMFOUTPUT']:
        env.pop(key,None)
    args=['pdflatex','-recorder','-no-shell-escape','-interaction=nonstopmode',
          '-file-line-error','-halt-on-error','Evidence.tex']
    for _ in range(passes):
        p=subprocess.run(args,env=env,cwd=path,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        if p.returncode:raise RuntimeError(p.stdout.decode(errors='replace')[-1400:])
    log=(path/'Evidence.log').read_text(errors='replace')
    if passes>=3:
        for phrase in ['undefined references','undefined citations','Overfull','Missing character:',
                       'multiply defined','pdfTeX warning']:
            assert phrase not in log,phrase
    files=set()
    for line in (path/'Evidence.fls').read_text(errors='replace').splitlines():
        if not line.startswith('INPUT '):continue
        f=(path/line[6:]).resolve()
        if path in f.parents and f.suffix in ['.tex','.pdf'] and f.name!='Evidence.pdf':
            files.add(f.relative_to(path).as_posix())
    return files

def build(target):
    import fitz
    assert not sys.flags.optimize
    TMP.mkdir(exist_ok=True)
    target.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        temp=Path(td).resolve()
        test=temp/'test'
        test.mkdir()
        for pattern in ['*.tex','tables/*.tex','figures/*.pdf']:
            for f in sorted(ROOT.glob(pattern)):
                if f.name in ['Letter.tex','field_section.tex','references.tex']:continue
                assert f.is_file() and not f.is_symlink()
                dest=test/f.relative_to(ROOT)
                dest.parent.mkdir(exist_ok=True)
                shutil.copyfile(f,dest)
        used=compile_at(test,1)
        assert 'Evidence.tex' in used and all(n in used for n in (
            'fainter_evidence.tex','figures/velocity_floor.pdf','tables/atlas_pages.tex'))
        print('Used',len(used),'TeX and figure files.')
        entries={n:(test/n).read_bytes() for n in sorted(used)}
        entries['README.txt']=README.encode()
        entries['Manifest.sha256']=''.join(hashlib.sha256(d).hexdigest()+'  '+k+'\n'
                                          for k,d in sorted(entries.items())).encode()
        out=temp/'Evidence_source.zip'
        with zipfile.ZipFile(out,'w') as z:
            for name,d in entries.items():
                info=zipfile.ZipInfo(name,date_time=(2026,12,28,0,0,0))
                info.external_attr=0o100644<<16
                z.writestr(info,d,compress_type=zipfile.ZIP_DEFLATED,compresslevel=8)
        isolated=temp/'isolated'
        isolated.mkdir()
        with zipfile.ZipFile(out) as z:
            assert len(z.namelist())==len(entries) and set(z.namelist())==set(entries)
            for name,d in entries.items():
                assert z.read(name)==d
                f=isolated/name
                f.parent.mkdir(exist_ok=True)
                f.write_bytes(z.read(name))
        assert compile_at(isolated,3)==used
        with fitz.open(ROOT/'Evidence.pdf') as ref,fitz.open(isolated/'Evidence.pdf') as doc:
            assert len(ref)==len(doc) and doc.get_toc()==ref.get_toc()
            for p,q in zip(ref,doc):
                assert p.rect==q.rect and p.get_text()==q.get_text(),p.number+1
                assert len(p.get_links())==len(q.get_links())
                assert p.get_pixmap().samples==q.get_pixmap().samples,p.number+1
            print('Isolated source compilation matches text, navigation counts and page renders on',len(doc),'pages.')
        shutil.copyfile(out,target)
    print(target.name,target.stat().st_size,'bytes',hashlib.sha256(target.read_bytes()).hexdigest())

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=TMP/'Evidence_source.zip')
    build(parser.parse_args().out)
