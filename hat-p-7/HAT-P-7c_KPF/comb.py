from corr import *
cals=sorted(glob.glob('spectra/C*'))
for arm in [1,3]:
 tr=trace(get(files[1],arm),arm)
 fc=[]
 for j,f in enumerate(cals):
  t=tr+((12.4 if arm==1 else -12.8) if j<2 else 0)
  x=strip(get(f,arm),t)
  fc.append(x[::-1] if arm==1 else x)
 fc=np.array(fc);np.save('comb%d'%arm,fc)
 for i in range(2,len(tr),5):
  xx=fc[:,i,1000:2000];xx-=gf(xx,8)
  print(arm,i,np.std(xx,axis=1).astype(int),np.round([cc(x,xx[2],10) for x in xx],2).T)
