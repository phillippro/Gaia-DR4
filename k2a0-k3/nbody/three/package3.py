from pathlib import Path
import zipfile,json
paths="""README.md tree.cpp fit.py batch make.py cal.py search.py init.py field.py pull.py ep.py getal.py ingest.py refs.py aip.py query3.py retry.py inspect3.py spectral.py stable.py random31.py survivors.py swap.py summarize.py verify.py paired.py check3.py residual.py report3.py package3.py run.sh runs.csv posterior.csv evidence.csv stability.csv random31.csv refined31.csv ias15.csv residual.csv grid""".split()
for i in range(3):
 paths.extend([s+str(i) for s in ['al','rv','sed','p','corr','spec','width','swap']]+[f'used{i}.csv',f'field{i}.csv'])
if __name__=='__main__':
 files=set(map(Path,paths+['Gaia_K3_CN.pdf','mam','EPOCH_PARAMETERS_RVS_SINGLE','EPOCH_PHOTOMETRY','main.csv','supp.csv','val.csv','K2A0_1102.csv']))
 for g in ['astro/*.vot','fits/*.fits','s??','v[012]','x??','b*.npz','ep?.npz','w?_?*_??','ref?']:
  files.update(p for p in Path('.').glob(g) if p.is_file())
 with zipfile.ZipFile('K2A0_Three.zip','w',8) as z:
  for p in sorted(files):z.write(p)
 with zipfile.ZipFile('K2A0_Three.zip') as z:print(len(z.namelist()),z.testzip())
