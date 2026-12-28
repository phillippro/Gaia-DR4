"""Rebuild from the frozen catalog products and compressed ESA packets."""
import subprocess as sp,sys,os
from pathlib import Path
if not __debug__:raise SystemExit("The checks require Python assertions. Please omit -O.")
os.chdir(Path(__file__).resolve().parent)
os.environ.update(MPLBACKEND='Agg',MPLCONFIGDIR=str(Path('tmp/mpl').resolve()),PYTHONDONTWRITEBYTECODE='1',
 OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1')
for p in ['results','tmp/chunks','tmp/mpl','output/pdf']:Path(p).mkdir(exist_ok=True,parents=True)
def run(s):
 print(s,flush=True)
 sp.run([sys.executable,*s.split()],check=True)
if '--paper' not in sys.argv:
 run('audit.py --selection')
 tables='--tables' in sys.argv
 if not tables:
  run('fetch_epochs.py')
  run('reduce.py bright faint orbit focus check --fresh')
 for s in ['geometry.py','geometry.py --new','shuffle.py','shuffle.py --new','shape.py','fields.py','quality.py','confirm.py','motion.py','focus.py','windows.py','strength.py','scale_check.py','noise_null.py','audit.py']:
  run(s+' --tables' if tables and s in ('audit.py','confirm.py') else s)
 run('forecast.py --tables' if tables else 'forecast.py --fresh')
 run('charts.py')
if '--no-tex' not in sys.argv:
 for name in ('Letter','Evidence'):
  for i in range(3):
   with open('tmp/'+name+'.txt','w') as log:
    sp.run(['pdflatex','-no-shell-escape','-halt-on-error','-interaction=nonstopmode',name+'.tex'],cwd='paper',check=True,stdout=log)
  src=Path('paper/'+name+'.pdf')
  Path('output/pdf/'+src.name).write_bytes(src.read_bytes())
