"""Offline reproduction using the frozen packet ledger. Run from this directory."""
from pathlib import Path
import argparse,subprocess,os,sys,shutil
from windows import M
def call(parts):
    print('Running',' '.join(parts),flush=True)
    subprocess.run(parts,cwd=M,check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true',help='Verify the packaged results and source tables without rebuilding intermediate arrays.')
    p.add_argument('--pdf',action='store_true',help='Recompile both documents after validation.')
    a=p.parse_args()
    for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS']:
        os.environ[name]='1'
    os.environ.update(MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1')
    call([sys.executable,'provenance.py'])
    call([sys.executable,'windows.py'])
    if not a.check:
        for job in ['scans.py','levels.py','external.py','curves.py','curves.py fresh',
                    'focal.py','effects.py','phase_check.py','tau_model.py',
                    'pixels.py --build','shape.py','mapping.py','masked.py','mask_test.py',
                    'replicate.py','threshold.py','attribution.py','onset.py','refit.py','boundary.py','independent_masks.py','edge.py',
                    'rank_change.py','flag_check.py','noise.py','information.py','test_information.py',
                    'charts.py','image_charts.py','mask_chart.py','information_chart.py','explore.py']:
            call([sys.executable]+job.split())
    call([sys.executable,'audit.py']+(['--tables'] if a.check else []))
    if a.pdf:
        for f in ['response','fields','pattern','map','target','windows','predict','remask','sensitivity']:
            shutil.copyfile(M/'figures'/(f+'.pdf'),M/'paper/figures'/(f+'.pdf'))
        for doc in ('Origin','Letter'):
            for _ in range(3):
                subprocess.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode',doc+'.tex'],cwd=M/'paper',check=True)
            log=(M/'paper'/(doc+'.log')).read_text(errors='replace')
            assert not any(k in log for k in ['undefined references','undefined citations','Overfull','Missing character:', 'float is stuck'])
    print('Replay checks passed.')
if __name__=='__main__':main()
