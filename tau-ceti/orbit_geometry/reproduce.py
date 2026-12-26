"""Reproduce the orbit and offset supplement. All steps work offline."""
from pathlib import Path
from hashlib import sha256
import argparse,os,subprocess,sys,shutil,time
HERE=Path(__file__).resolve().parent
PARENT=Path(os.environ.get('TAU_STUDY',HERE.parent/'independent_validation')).resolve()
ENV=os.environ.copy()
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    ENV[key]='1'
ENV.update(PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(HERE/'tmp/mpl'),MPLBACKEND='Agg',TAU_STUDY=str(PARENT))
ENV.pop('PYTHONPATH',None)
ENV.pop('PYTHONOPTIMIZE',None)
def run(*args):
    start=time.monotonic()
    print('Running',' '.join(map(str,args)),flush=True)
    subprocess.run(args,cwd=HERE,env=ENV,check=True)
    print('Done',args[1],round(time.monotonic()-start,1),'s',flush=True)

def check_draws():
    files=[f'{kind}_{name}.tsv' for kind in ('offset','preserve') for name in ('training','rules','draws')]
    manifest=HERE/'Orbit.sha256'
    if not manifest.is_file():raise FileNotFoundError('--reuse-training needs the packaged Orbit.sha256')
    sums={name:h for h,name in (s.split('  ',1) for s in manifest.read_text().splitlines())}
    for name in files:
        assert sha256((HERE/name).read_bytes()).hexdigest()==sums[name],name
    print('Reusing six checked calibration tables',flush=True)

def main():
    if not __debug__:raise RuntimeError('Run Python without -O')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reuse-training',action='store_true',help='verify and reuse the six archived resampling tables')
    ap.add_argument('--check-js',action='store_true',help='test the exported calculator with Node.js')
    ap.add_argument('--paper',action='store_true',help='compile the supplement with pdfLaTeX')
    ap.add_argument('--combine',action='store_true',help='also create the integrated PDF with PyMuPDF')
    ap.add_argument('--stage',choices=['geometry','training','evaluation','products','all'],default='all',
                    help='run one stage only, using existing outputs of the others')
    a=ap.parse_args()
    if a.stage not in ('products','all') and (a.check_js or a.paper or a.combine):ap.error('products stage required')
    if not (PARENT/'output/refits.npz').is_file():ap.error('extract independent_validation next to orbit_geometry or set TAU_STUDY')
    for d in ('tmp/tex','tmp/mpl','figures'):(HERE/d).mkdir(parents=True,exist_ok=True)
    def stage(name):return a.stage in ('all',name)
    def scripts(names):
        for k in names.split():run(sys.executable,k+'.py')
    if stage('geometry'):
        scripts('extract rv_band envelope threshold sensitivity refit_ccd audit_geometry rv_phase '
                'hipparcos common audit_cells influence refine_influence offset_range sensitivity_joint band_check band_refine band_joint band_phase')
    if stage('training'):
        scripts('offset_point preserve_point')
        if a.reuse_training:check_draws()
        else:scripts('offset_training')
    elif a.reuse_training:check_draws()
    if stage('evaluation'):
        scripts('offset_target offset_controls audit_offset preserve_assess preserve_geometry '
                'host_validation stable_followup nss_controls nss_filter nss_sensitivity check_application')
    if stage('products'):
        scripts('plots protect_plot control_plot band_plot explorer comparison verify')
        if a.check_js:
            run('node','check_explorer.js')
            run('node','check_compare.js')
        if a.paper or a.combine:
            for _ in (1,2):
                run('pdflatex','-interaction=nonstopmode','-halt-on-error','-output-directory=tmp/tex','Orbit_check.tex')
            log=(HERE/'tmp/tex/Orbit_check.log').read_text(errors='replace')
            assert 'Overfull' not in log and '(9 pages,' in log
            shutil.copyfile(HERE/'tmp/tex/Orbit_check.pdf',HERE/'Orbit_check.pdf')
        if a.combine:run(sys.executable,'combine.py')
if __name__=='__main__':main()
