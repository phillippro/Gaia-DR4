from spec import *
fl=sorted(glob.glob('spectra/F*'))
for arm in [1,3]:
 tr=trace(get(files[1],arm),arm)
 a=[]
 for j,f in enumerate(fl):
  t=tr+((12.4 if arm==1 else -12.8) if j<2 else 0)
  x=strip(get(f,arm),t)
  a.append(x[::-1] if arm==1 else x)
 np.save('flat%d'%arm,a)
