import numpy as np,pandas as pd,zipfile,fitz
F=pd.read_csv('runs.csv')
assert len(F)==27
for i in range(3):
 for k in (3,22,31):
  for s in (11,22,33):
   f=f'{i}_{k}_{s}';z=np.load('b'+f+'.npz')
   assert z['trace'][-1,0]==1 and np.isfinite(z['values']).all()
   assert abs(np.loadtxt('w'+f)[:,2].sum()-1)<1e-6
assert len(pd.read_csv('stability.csv',header=None).drop_duplicates([0,1,2]))==27
assert len(pd.read_csv('random31.csv',header=None))==36
assert len(pd.read_csv('refined31.csv',header=None))==2
a=fitz.open('new/Gaia_K3_CN.pdf');b=fitz.open('Gaia_K3_CN.pdf')
assert len(a)==28 and all(a[i+5].get_text()==b[i].get_text() for i in range(23))
for i in range(5):
 a[i].get_pixmap(matrix=fitz.Matrix(.61,.61)).save(f'preview{i}.png')
print('checks passed')
