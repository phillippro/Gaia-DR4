"""Rebuild the external-template shifts in an isolated directory.

The neighbouring survey is opened read-only. Its current calibration sources
and the observations are checked against a dated manifest. No downloaded
raw spectra or pre-existing intermediate .npy files are needed.
"""
from pathlib import Path
import tempfile,shutil,sys,subprocess,os,hashlib,csv
BASE=Path(__file__).resolve().parents[1];D=BASE/'spectral'
SOURCE=Path(os.environ.get('COMPANION_DATA',BASE.parent/'companion-data'))
REQUIRED=('input/crires_headers.csv input/crires_blocks.npz raw/sky_dry.fits raw/sky_wet.fits '
          'raw/hband_leo.fits raw/hband_ori.fits raw/hband_beta.fits inventory.py '
          'atmosphere.py spectra.py crires_input.py calibrate.py').split()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(capture=False):
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',
             NUMEXPR_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    hashes=''.join(sha(SOURCE/a)+'  '+a+'\n' for a in REQUIRED)
    manifest=D/'first_pass.sha256'
    if capture:
        assert not manifest.exists()
        manifest.write_text(hashes)
    assert hashes==manifest.read_text()
    with tempfile.TemporaryDirectory(prefix='hband_') as path:
        p=Path(path)
        for sub in ['input','raw','results','scratch','spectral']:(p/sub).mkdir()
        for a in REQUIRED:shutil.copyfile(SOURCE/a,p/a)
        for f in ['disjoint.py','crires_headers.csv','upstream.sha256','crires_telluric.csv']:
            shutil.copyfile(D/f,p/'spectral'/f)
        subprocess.run([sys.executable,'calibrate.py'],check=True,cwd=p,env=env)
        a=p/'scratch'/'calibrated.npy'
        print(sha(a),a.name,flush=True)
        assert sha(a)==(D/'upstream.sha256').read_text().split()[0]
        if os.environ.get('BD_SAVE_FIRST'):
            dest=Path(os.environ['BD_SAVE_FIRST'])
            assert not dest.exists() or sha(a)==sha(dest)
            if not dest.exists():shutil.copyfile(a,dest)
        env['BD_FIRST_PASS']=str(a)
        subprocess.run([sys.executable,'spectral/disjoint.py'],check=True,cwd=p,env=env)
        b=p/'spectral'/'disjoint.csv'
        print(sha(b),b.name,flush=True)
        assert sha(b)==sha(D/b.name)
if __name__=='__main__':run('--capture' in sys.argv)
