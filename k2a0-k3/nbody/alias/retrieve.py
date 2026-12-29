from fetch import *
from zipfile import ZipFile
import json,hashlib
if not pathlib.Path('mast').exists():get(jobs[2])
with ZipFile('mast') as z:
 for n in z.namelist():
  if n.endswith('.fits'):pathlib.Path(n.split('/')[-1]).write_bytes(z.read(n))
import gaia,spoc
