"""Compile the self-contained Letter with pdfLaTeX, checking the final log."""
from pathlib import Path
import subprocess
import re
import shutil
import os

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'output'/'pdf'
TMP = ROOT/'tmp'/'pdfs'
PDF = 'SN2015da_SN2017hcc_ApJL_review_v3.pdf'

def build():
    os.environ.setdefault('SOURCE_DATE_EPOCH','1798588800')
    OUT.mkdir(parents=True,exist_ok=True)
    TMP.mkdir(parents=True,exist_ok=True)
    command=['pdflatex','-halt-on-error','-no-shell-escape','-interaction=nonstopmode',
             '-file-line-error','-output-directory=tmp/pdfs','main.tex']
    for i in range(3):
        proc=subprocess.run(command,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (TMP/f'run{i+1}.txt').write_bytes(proc.stdout)
        if proc.returncode:
            raise SystemExit(proc.stdout.decode(errors='replace')[-2200:])
    log=(TMP/'main.log').read_text(errors='replace')
    issues=re.findall(r'.*(?:Overfull \\[hv]box|Undefined control|undefined (?:references|citations)|'
                      r'(?:Reference|Citation) .*undefined|multiply defined|Rerun to get|'
                      r'pdfTeX warning.*destination|Missing character:|Float too large|float (?:is )?stuck|was incomplete).*',log,flags=re.I)
    if issues:
        raise SystemExit('\n'.join(issues))
    assert (TMP/'main.pdf').read_bytes().startswith(b'%PDF-')
    shutil.copyfile(TMP/'main.pdf',OUT/PDF)
    print(OUT/PDF)
    print(re.search(r'\(\d+ pages?,\s+\d+ bytes\)',log).group(0))

if __name__=='__main__': build()
