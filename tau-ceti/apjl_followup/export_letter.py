#!/usr/bin/env python3
"""Build and verify an editable, stand-alone AASTeX working draft."""
from pathlib import Path
import argparse,hashlib,os,re,shutil,subprocess,tempfile,zipfile
from reproduce import ROOT,TMP,AAS_SHA
README="""Working draft for author review. No submission is implied.

Compile Letter.tex with pdfLaTeX three times. The references and numerical table
are in the source. Keep the four figure PDFs in their figures subdirectory.
No Python code, remote data, or external bibliography processing is required.
This format uses the AAS class obtained from the official distribution at
https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip
The class is unmodified. Its copyright and license are in aastex702.cls.

The draft is anonymous. The authors need to oversee the science, independently
validate results and citations, prepare their own final text, complete attribution
and disclosures, and arrange a separate data release before considering submission.
See https://journals.aas.org/author-llm-guidelines/ for journal guidance.
"""
def build(target,check=True):
    source=(ROOT/'Letter.tex').read_text()
    for fn in ['field_section.tex','tables/cases.tex','references.tex']:
        marker=r'\input{'+fn+'}'
        assert source.count(marker)==1
        source=source.replace(marker,(ROOT/fn).read_text().rstrip())
    assert r'\input{' not in source
    figs=re.findall(r'\\includegraphics\[[^]]+\]\{(figures/[a-z]+\.pdf)\}',source)
    assert len(figs)==len(set(figs))==4
    path=next((p for p in [TMP/'aastex702.zip',ROOT/'vendor/aastex702.zip'] if p.is_file()),None)
    if path is None:raise RuntimeError('Official AASTeX ZIP unavailable. See Reproduce.md.')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==AAS_SHA
    with zipfile.ZipFile(path) as dist:cls=dist.read('aastex702.cls')
    entries={'Letter.tex':source.encode(),'README.txt':README.encode(),'aastex702.cls':cls}
    entries.update({fn:(ROOT/fn).read_bytes() for fn in figs})
    TMP.mkdir(exist_ok=True)
    target.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        root=Path(td)
        out=root/'source.zip'
        with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED) as z:
            for name,content in entries.items():
                item=zipfile.ZipInfo(name,date_time=(2026,12,26,0,0,0))
                item.external_attr=0o100644<<16
                z.writestr(item,content,compress_type=zipfile.ZIP_DEFLATED,compresslevel=8)
        with zipfile.ZipFile(out) as z:
            assert z.testzip() is None and set(z.namelist())==set(entries)
            for name in entries:
                f=root/name;f.parent.mkdir(exist_ok=True)
                f.write_bytes(z.read(name))
        if check:
            import fitz
            env=os.environ.copy()
            for k in ['TEXINPUTS','BIBINPUTS','BSTINPUTS']:env.pop(k,None)
            cmd=['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','Letter.tex']
            for _ in range(3):
                ans=subprocess.run(cmd,env=env,cwd=root,capture_output=True)
                if ans.returncode:raise RuntimeError(ans.stdout.decode(errors='replace')[-1200:])
            log=(root/'Letter.log').read_text(errors='replace')
            assert all(w not in log for w in ['undefined references','undefined citations','Overfull','Missing character:'])
            if (ROOT/'Letter.pdf').is_file():
                ref=fitz.open(ROOT/'Letter.pdf');draft=fitz.open(root/'Letter.pdf')
                assert len(ref)==len(draft)
                # The AAS draft dateline is set to the date of compilation.
                def text(p):
                    return re.sub('Draft version [a-zA-Z]+ [0-9]+, [0-9]{4}','Draft',p.get_text(),flags=re.IGNORECASE)
                for i in range(len(draft)):
                    assert text(ref[i])==text(draft[i]),'Typesetting differs on page '+str(i+1)
                print('Compiled isolated ZIP and matched text on all',len(ref),'pages.')
            else:print('Compiled isolated source. No reference PDF to compare.')
        shutil.copyfile(out,target)
    print(target.name,target.stat().st_size,'bytes',hashlib.sha256(target.read_bytes()).hexdigest())
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=TMP/'Letter_source.zip')
    parser.add_argument('--no-check',action='store_true',help='Skip the compilation check.')
    a=parser.parse_args()
    build(a.out,not a.no_check)
