"""Offline rebuild of the revised analysis and figures, optionally including the Letter."""
import argparse
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parent

def main():
    if not __debug__:raise SystemExit('Run without -O to enable validation.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis-only',action='store_true',help='Stop before the typesetting steps.')
    args=parser.parse_args()
    os.chdir(ROOT)
    for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[k]='1'
    mpl=ROOT/'tmp'/'mpl-rebuild'
    mpl.mkdir(parents=True,exist_ok=True)
    # Index only Matplotlib's own, relocatable fonts. Avoid system font enumeration
    # in the macOS sandbox. Versions with a different cache ID rebuild as usual.
    shutil.copyfile(ROOT/'provenance'/'fontlist-v390.json',mpl/'fontlist-v390.json')
    os.environ['MPLCONFIGDIR']=str(mpl)
    os.environ['SOURCE_DATE_EPOCH']='1798588800'
    subprocess.run([sys.executable,'-B','check.py'],check=True)
    for f in ['measure','line_response','partition','ground','muse','register','optical','colour_check',
              'thermal','mixture','delays','late','audit','crosscheck','examples','examples_audit',
              'mass_budget','rise_checks','figures']:
        print('\n>>>',f,flush=True)
        runpy.run_path(str(ROOT/(f+'.py')),run_name='__main__')
    if not args.analysis_only:
        for file in ['verify.py','build.py']:
            subprocess.run([sys.executable,'-B',file],check=True)
    print('\nRebuild completed successfully.')
if __name__=='__main__':main()
