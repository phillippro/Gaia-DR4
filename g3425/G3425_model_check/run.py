import os,sys,subprocess
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
for fn in ["geom","weights","lines","testfull"]:
 subprocess.run([sys.executable,fn+".py"],env=env,check=True)
