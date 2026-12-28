#!/usr/bin/env python3
"""Offline workflow. See Reproduce.md before regenerating results."""
from pathlib import Path
import argparse, hashlib, os, shutil, subprocess, sys, time, zipfile
ROOT=Path(__file__).resolve().parent
TMP=ROOT/'tmp'
LOG=TMP/'log'
TEX=TMP/'tex'
AAS_SHA='008ed27b62a3b1689a256a53893df05080cd01b754b206f4833f864cb16fc25f'
CLASS_PATH=ROOT/'across_G'/'paper'/'aastex702.cls'
CLASS_DIGEST='0ee51ff72a4d0b608a1885e87cddad4bcb41efacb852889de97637671c74d8ad'

def bundled_class():
    data=CLASS_PATH.read_bytes()
    if hashlib.sha256(data).hexdigest()!=CLASS_DIGEST:
        raise RuntimeError('Unexpected AASTeX class digest')
    return data

# The two literature figures are passive inputs on a normal replay.
STEPS={
    'extract':['digitize','check_figure','galland'],
    'census':['select_epochs','population','additional','field_select','rvs_select','kepler_cases','identify'],
    'ground':['spectra','velocities','phase','reductions'],
    'sky':['orientation','astrometry','detector','source_audit','response','robustness','covariance','population_audit','export_scans','harmonic'],
    'space':['hip','rvs','cross_checks'],
    'joint':['check_physical','joint','rephase','rv_orbits','sophie_check','tau_profile','check_tau','season','espresso','joint_null','joint_null_check'],
    'power':['controls','simulation','matched','alignment'],
    'field':['field','field_checks','transfer','tau_example','magnitude','beta_her'],
    'extension':['replay_extension'],
    'render':['plots','extension_plots','checksplots','atlas','tables','make_atlas','exofit_page','harmonic_page','magnitude_page','catalogue','inspector'],
    'paper':['Letter','Evidence'],
    'check':['verify'],
}
def environment():
    ev=os.environ.copy()
    for k in ['PYTHONPATH','TAU_STUDY']:ev.pop(k,None)
    for k in 'VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS OMP_NUM_THREADS NUMEXPR_NUM_THREADS MKL_NUM_THREADS'.split():ev[k]='1'
    ev.update(PYTHONDONTWRITEBYTECODE='1',PYTHONUNBUFFERED='1',MPLBACKEND='Agg',MPLCONFIGDIR=str(TMP/'mpl'),
             TEXINPUTS=str(TEX)+'//'+os.pathsep+ev.get('TEXINPUTS',''))
    return ev
def prepare_tex():
    """Use the unmodified AAS class, either from the official archive or TeX Live."""
    if CLASS_PATH.is_file():
        (TEX/'aastex702.cls').write_bytes(bundled_class())
        return
    for src in [TMP/'aastex702.zip',ROOT/'vendor'/'aastex702.zip']:
        if not src.is_file():continue
        if hashlib.sha256(src.read_bytes()).hexdigest()!=AAS_SHA:raise RuntimeError('Check the official AASTeX archive')
        with zipfile.ZipFile(src) as z:
            for basename in ['aastex702.cls','aasjournalv7.1.bst']:
                (TEX/basename).write_bytes(z.read(basename))
        return
def execute(name,env):
    log=LOG/('replay_'+name+'.log')
    command=[sys.executable,'-B','-u',name+'.py']
    repeats=1
    if name in ['galland','kepler_cases']:
        command=[sys.executable,'-B','-u','-c','import kepler; kepler.'+('galland' if name=='galland' else 'make_cases')+'()']
    if name in ['Evidence','Letter']:
        if name=='Letter':prepare_tex()
        command=['pdflatex','-no-shell-escape','-halt-on-error','-file-line-error',
                 '-interaction=nonstopmode','-output-directory=tmp/tex',name+'.tex']
        repeats=3
    with log.open('w') as f:
        for _ in range(repeats):
            result=subprocess.run(command,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
            if result.returncode:
                print(log.read_text(errors='replace')[-2400:])
                raise SystemExit('Stopped at '+name+'. See '+str(log))
    if name in ['Evidence','Letter']:
        info=(TEX/(name+'.log')).read_text(errors='replace')
        if any(x in info for x in ['There were undefined references','There were undefined citations',
                       'multiply defined','Overfull \\hbox','Overfull \\vbox','Missing character:']):
            raise SystemExit('Inspect '+name+'.log for references, links or layout')
        shutil.copy2(TEX/(name+'.pdf'),ROOT/(name+'.pdf'))
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stages',nargs='*',help='One or more of '+', '.join(STEPS)+', all, or everything. Default is check.')
    parser.add_argument('--start',help='Resume at a specific script in the chosen stages')
    parser.add_argument('--list',action='store_true',help='Print steps only')
    args=parser.parse_args()
    if args.list:
        for stage,v in STEPS.items():print(stage,' '.join(v))
        return
    if sys.flags.optimize:raise SystemExit('Assertions are part of the scientific checks. Omit -O.')
    for d in [LOG,TEX,TMP/'mpl',ROOT/'out',ROOT/'figures',ROOT/'tables']:d.mkdir(parents=True,exist_ok=True)
    keys=args.stages or ['check']
    if keys==['everything']:keys=list(STEPS)
    if keys==['all']:keys=list(STEPS)[1:]
    if not set(keys).issubset(STEPS):parser.error('Unknown stage. See --list.')
    steps=[v for name in keys for v in STEPS[name]]
    if args.start:
        if args.start not in steps:parser.error('That script is outside the chosen stages.')
        steps=steps[steps.index(args.start):]
    env=environment()
    start=time.monotonic()
    for i,name in enumerate(steps,1):
        print('[%02d/%02d] %s   %.1fs'%(i,len(steps),name,time.monotonic()-start),flush=True)
        execute(name,env)
    print('Finished %d steps in %.1fs. Logs in tmp/log.'%(len(steps),time.monotonic()-start))
if __name__=='__main__':main()
