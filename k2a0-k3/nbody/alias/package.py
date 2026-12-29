import json,zipfile
from pathlib import Path
paths=sorted([p.name for p in Path('.').glob('*.py') if p.name!='tess.py']+"""README.md run.sh obs sec rv_meta.csv seeds.json calibrated.csv refit.csv blend.csv ccf.csv lines.csv hydrogen.csv phot1.csv phot2.csv red.csv rotation.csv scanlog stresslog globlog roblog leaklog auxlog speclog""".split())
if __name__=='__main__':
 files=set(map(Path,paths+['tic','phlog2','callog','harmout','redlog','rotlog','blog']))
 for g in ['*.csv','*.npz','*.fits','../follow/ap*.fits']:files.update(Path('.').glob(g))
 for d,s in [('six','tree.cpp model.py restore.py inputs.json initial.json apogee.csv rv.dat al.dat data.npz verify/Gaia_K3_CN.pdf'),('follow','tod.py visits.csv tpl.csv red.csv SHA256SUMS download.py getfits.py mam.txt')]:
  files.update(Path('..')/d/n for n in s.split())
 with zipfile.ZipFile('Gaia_K3_Alias.zip','w',8) as z:
  for p in sorted(files):z.write(p,p.resolve().relative_to(Path.cwd().parent))
 with zipfile.ZipFile('Gaia_K3_Alias.zip') as z:print(len(z.namelist()),z.testzip())
