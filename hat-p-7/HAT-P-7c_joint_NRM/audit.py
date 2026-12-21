import numpy as np,pandas as pd
import combine as d
a=pd.read_pickle('orbits.pkl')
for key,b in a.groupby('sample'):
 if key=='KPF':import kdata as z
 else:z=d
 b=b.sample(n=300,random_state=12,weights='wt')
 M,w,i,P,e,amp=[b[k].values[:,None] for k in ['M','w','inc','period','ecc','sma']]
 amp=amp*b.mass.values[:,None]/(1047.35*b.star.values[:,None]+b.mass.values[:,None])*np.sin(np.deg2rad(i))
 total=b.chi.to_numpy().copy()
 for j,(t,y,h,s) in enumerate([(z.tr,z.rv,z.R,z.rerr),(z.tt,z.dt,z.B,z.s)]):
  l=M+2*np.pi*t/P;E=l+.85*e*np.sign(np.sin(l))
  for _ in range(12):E-=(E-e*np.sin(E)-l)/(1-e*np.cos(E))
  x=np.cos(E);v=np.sin(E);c=np.sqrt(1-e*e)
  yhat=amp*(4740.47*2*np.pi/P*(c*x*np.cos(w)-v*np.sin(w))/(1-e*x) if j==0 else 499.005*(c*v*np.cos(w)+(x-e)*np.sin(w)))
  r=(y-yhat)/s;q=np.linalg.qr(h/s[:,None])[0]
  chi=((r-(r@q)@q.T)**2).sum(1);print(key,len(t),np.percentile(chi,[5,50,95]));total+=chi
 print('total',np.percentile(total,[5,50,95]))
