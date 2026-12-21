import numpy as np,csv
from pathlib import Path
def get(m=1,tag='base'):
 return np.vstack([np.load(f'{m}_{s}_{tag}.npz')['a'] for s in (15,42)])
def pars(a,star=.7):
 P,e,w,ph,K,g,b,sd,ci,node,m,alpha,lr=a.T
 def mass(f):
  a=0
  for _ in range(12):a=(f*(star+a)**2)**(1/3)
  return a*1047.35
 f=(alpha/25.17)**3/(P/365.25)**2
 return np.c_[P,e,K,mass(f),np.degrees(np.arccos(abs(ci))),np.degrees(np.arccos(ci)),alpha,mass(f*(1-ci*ci)**1.5),b,sd]
hdr='P_d e K_ms mass_Mj ifold_deg i_deg alpha_mas min_mass_Mj drift_msyr rms_ms'.split()
with open('summary.csv','w') as file:
 w=csv.writer(file);w.writerow(['model','parameter','p05','p16','p50','p84','p95'])
 for m,tag,lab in [(1,'base','joint'),(1,'rvonly','RV_only'),(0,'base','no_drift'),(2,'base','nightly'),(1,'base','M085')]+[(1,k,k) for k in ['jerk','corr','lowe','flatK','noharm','q054','q075','Gaia']]+[(3,'base','independent'),(4,'base','fixed963')]:
  if not Path(f'{m}_42_{tag}.npz').exists():continue
  a=get(m,tag);p=pars(a,.85 if lab=='M085' else .7)
  if lab=='joint':
   print('retro',np.mean(a[:,8]<0))
   np.savetxt('posterior.csv',np.c_[p,a[:,2],2452500+a[:,0]*a[:,3],a[:,9]],delimiter=',',header=','.join(hdr+['omega_star_rad','Tperi_JD','node_rad']),fmt='%.9g',comments='')
  for k,h in enumerate(hdr):w.writerow([lab,h,*np.percentile(p[:,k],[5,16,50,84,95])])
  print(lab,np.percentile(p[:,3],[16,50,84,95]).round(2),np.percentile(p[:,4],[5,16,50,84]).round(1))
