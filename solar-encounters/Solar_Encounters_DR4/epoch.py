import numpy as np,glob,csv
from scipy.stats import f
out=[]
for file in sorted(glob.glob('[0-9]*.csv')):
 D=[]
 for r in csv.DictReader(open(file)):
  m=np.array(r['used_by_agis_al'][1:-1].split(', '))=='true'
  if not m.any():continue
  def get(k):return np.array(r[k][1:-1].split(','),float)[m]
  a,y,e,t=map(get,['scan_pos_angle','centroid_pos_al','centroid_pos_error_al','obs_time_tcb'])
  w=e**-2
  D.append([np.average(i,weights=w) for i in (np.sin(np.deg2rad(a)),np.cos(np.deg2rad(a)),y,t)]+[float(r['parallax_factor_al']),len(a),float(r['obs_time_bary_corr'])])
 s,b,y,t,p,n,c=np.array(D).T;t=(t+c)/8.64e13;u=t/365.25-7.5
 X=np.array([s,b,u*s,u*b,p]).T;Q=np.linalg.qr(X)[0];y=1000*(y-Q@(Q.T@y))
 P=np.geomspace(60,3200,360)
 def basis(period):
  l=2*np.pi*t/period
  Z=np.array([s*np.sin(l),s*np.cos(l),b*np.sin(l),b*np.cos(l)]).T
  return np.linalg.qr(Z-Q@(Q.T@Z))[0].T
 L=np.vstack([basis(period) for period in P])
 def score(y):return np.sum((L@y).reshape(len(P),4,-1)**2,axis=1)
 rng=np.random.default_rng(710);v=score(y)[:,0];g=np.cumsum(np.r_[True,np.diff(t[np.argsort(t)])>1])[np.argsort(np.argsort(t))]
 null=np.concatenate([score(y[:,None]*rng.choice([-1,1],size=(g.max()+1,250))[g]).max(0) for _ in range(20)])
 row=[file[:-4],len(y),int(n.sum()),g.max(),round(np.ptp(t),1),round(np.std(y),2),round(P[v.argmax()],2),round((1+sum(null>=v.max()))/5001,4)]
 out.append(row);print(*row)
with open('screen.csv','w') as fp:
 w=csv.writer(fp);w.writerow('source_id,transits,ccd,groups,days,rms_uas,peak_d,sign_fap'.split(','));w.writerows(out)
