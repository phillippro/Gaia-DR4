#!/usr/bin/env python3
"""Offline entry points for the J1249 thermal microlensing test.

Start with 'verify' in a clean copy or 'test' to check the fitted data.
Run workflows that overwrite results in a second copy. This driver never
accesses the network. For the optional archive inputs use src/fetch_data.py.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import hashlib
import json
import time

P=Path(__file__).resolve().parent
PY=sys.executable
ENV=dict(os.environ)
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:
    ENV[name]='1'
ENV.update(PYTHONDONTWRITEBYTECODE='1',PYTHONPATH=str(P/'src'),MPLCONFIGDIR=str(P/'tmp/mpl'),
           NUMBA_CACHE_DIR=str(P/'tmp/numba'),PYTHONHASHSEED='0')
def check_file(digest,filename):
    with (P/filename).open('rb') as f:
        h=hashlib.sha256()
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    if h.hexdigest()!=digest:raise RuntimeError('Digest mismatch for '+filename)
def verify():
    path=P/'SHA256SUMS'
    lines=path.read_text().splitlines()
    if not lines:
        raise RuntimeError('Empty manifest')
    seen=set()
    for line in lines:
        digest,filename=line.split('  ',1)
        if filename in seen or not (P/filename).resolve().is_relative_to(P):
            raise RuntimeError('Unexpected manifest entry: '+filename)
        seen.add(filename)
        check_file(digest,filename)
    print(len(lines),'digests matched',path.name,flush=True)
def call(*args):
    print('Running',' '.join(map(str,args)),flush=True)
    subprocess.run(list(map(str,args)),cwd=P,env=ENV,check=True)
def script(name,*args):call(PY,'-u',P/'src'/(name+'.py'),*args)
def bounds():
    output=subprocess.check_output([PY,'-I','-S','src/limit.py'],cwd=P,env=ENV)
    assert json.loads(output)['ZTF']['peak_n']==4
    (P/'results/independent.json').write_bytes(output)
    for name in ['brightness','thermal','motion_bound','binary_bound','binary_support','crosscheck']:
        script(name)
def core():
    bounds()
    for name in ['spectrum_scale','instrument','images','raw_ztf','field_check',
                 'paired','paired_field','robust_flux','continuum']:
        script(name)
    extra_photometry()
def extra_photometry():
    script('peak_review')
    script('common_psf')
    script('airmass')
    grid=subprocess.check_output([PY,'-S','src/host_times.py'],cwd=P,env=ENV)
    (P/'checks/host_times.csv').write_bytes(grid)
def resample():
    # Optional, expensive. Use a fresh copy to preserve the archived estimates.
    # Supplying VBMicrolensing via pip is sufficient. The optional C++ batch
    # extension built by src/build_vbm.sh should match the same version.
    if list((P/'tmp').glob('refine_*')) or list((P/'tmp').glob('importance_*')):
        raise RuntimeError('Use a fresh copy with no local particle cache for resampling.')
    script('check_binary','--compute')
    script('binary_support','--compute')
    for family,seeds in [('base',range(651,655)),('wide',range(781,784)),
                         ('joint',range(811,815)),('widejoint',range(891,894))]:
        for seed in seeds:
            flags=['--restart']
            if 'wide' in family:flags+=['--wide','--power','10']
            if 'joint' in family:flags+=['--joint','--steps','12']
            script('smc',seed,*flags)
            script('refine',family+'_'+str(seed))
    script('importance',*range(901,913))
def replay():
    for section in ['base','stress']:script('run_smooth',section)
    script('feasible')
    script('matched')
    script('hyper')
    for family in ['base','wide']:
        script('run_binary',family)
        script('bridge',family)
    script('importance_report')
    script('leave_visit')
    script('transit_check')
def tests():
    call(PY,'-m','unittest','discover','-s','tests','-v')
def preflight(mode):
    if mode in ['checks','quick','replay','resample']:
        if not (P/'data/images_r.zip').is_file():
            raise SystemExit('Missing archive data. Run python3 src/fetch_data.py contrast first.')
        try:
            call(PY,'-I','-S','src/fetch_data.py','contrast','--verify')
        except subprocess.CalledProcessError:
            raise SystemExit('Check the input error above. Run python3 src/fetch_data.py contrast to add missing files.') from None
    if mode in ['scores','replay']:
        from src.restore_models import FILES
        missing=[name for name in FILES if not (P/'results'/name).is_file()]
        if missing:
            raise SystemExit('Missing %d curve files. Run python3 src/restore_models.py first.'%len(missing))
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',nargs='?',default='test',
              choices=['verify','test','bounds','figures','proof','scores','quick','checks','replay','resample'])
    parser.add_argument('--pdf',action='store_true',help='Also build both AASTeX proofs.')
    args=parser.parse_args()
    if args.mode=='verify':
        verify()
        return
    for name in ['logs','checks','results','tmp','tmp/mpl','tmp/numba','figures','output/pdf']:
        (P/name).mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    preflight(args.mode)
    if args.mode=='checks':extra_photometry()
    if args.mode=='bounds':bounds()
    if args.mode in ['quick','replay','resample']:core()
    if args.mode=='resample':resample()
    if args.mode in ['scores','replay','resample']:replay()
    if args.mode in ['scores','quick','replay','resample']:
        for name in ['check_binary','calibration']:script(name)
    if args.mode in ['figures','scores','quick','replay','resample']:
        for name in ['tables','figures','figure_data','check_figures']:script(name)
    if args.mode in ['figures','scores','quick','replay','resample','proof']:
        call(PY,'-I','-S','src/package_latex.py')
    if args.mode!='proof':tests()
    if args.pdf or args.mode=='proof':call('bash','src/build.sh')
    print('Completed in %.1f s'%(time.monotonic()-start),flush=True)
if __name__=='__main__':main()
