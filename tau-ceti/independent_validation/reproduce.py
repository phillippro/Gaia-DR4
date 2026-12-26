"""Rebuild the numerical release from the included inputs and public Gaia packets, offline."""
import argparse,os,subprocess,sys,time,shlex
from pathlib import Path
ROOT=Path(__file__).resolve().parent
PHASES={
    'baseline': ['mirror_check.py','annual/replicate.py --validation epoch --output observation',
                 'study.py','transfer.py','injections.py'],
    'target': ['positive.py','target_checks.py','face_check.py','target_simulation.py',
               'endpoints.py','field_comparison.py'],
    'cohorts': ['colour.py','companion_checks.py','alias_test.py','covariance.py','noise_test.py',
                'outer_test.py','outer_controls.py','frequency.py --outer','sky_blocks.py'],
    'brightness': ['cap_test.py'],
    'products': ['lick_check.py','known_rv.py','long_trial.py','products.py','host_groups.py','explore.py','verify.py']
}
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase',choices=PHASES,action='append',help='By default run all phases in order')
    parser.add_argument('--exofit',action='store_true',help='Optional cross-check using the separate original ExoFit.zip')
    parser.add_argument('--figures',action='store_true',help='Render vector figures')
    parser.add_argument('--paper',action='store_true',help='Render vector figures and typeset the draft with pdfLaTeX')
    a=parser.parse_args()
    extra=ROOT/'tmp'
    extra.mkdir(exist_ok=True)
    for d in ['output','checks','figures','tmp/mpl','tmp/tex']:
        (ROOT/d).mkdir(exist_ok=True)
    env=os.environ.copy()
    env.pop('PYTHONPATH',None)
    env.update(MPLBACKEND='Agg',MPLCONFIGDIR=str(extra/'mpl'),PYTHONDONTWRITEBYTECODE='1',
               PYTHONUNBUFFERED='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',
               NUMEXPR_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(cmd):
        start=time.monotonic()
        print('Running',' '.join(cmd),flush=True)
        subprocess.run(cmd,cwd=ROOT,check=True,env=env)
        print('Finished',cmd[1],'in',round(time.monotonic()-start,2),'seconds',flush=True)
    if not __debug__:parser.error('Use unoptimized Python to enable the checks.')
    if a.phase and 'baseline' not in a.phase and any(x in a.phase for x in ['cohorts','products']):
        run([sys.executable,'packets.py','--expand'])
    for phase,cmds in PHASES.items():
        if a.phase and phase not in a.phase: continue
        for c in cmds:
            run([sys.executable,*shlex.split(c)])
            if c=='target_checks.py' and a.exofit:
                run([sys.executable,'exofit_check.py'])
    if a.figures or a.paper:
        run([sys.executable,'figures.py','--first','--second','--simulation','--exo','--outer','--brightness','--long','--rv-hosts','--hosts'])
    if a.paper:
        import shutil
        for _ in range(2):
            run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory=tmp/tex','paper.tex'])
        shutil.copyfile(extra/'tex/paper.pdf',ROOT/'Tau_Ceti_DR4.pdf')
if __name__=='__main__':main()

