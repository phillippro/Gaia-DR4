import numpy as np,csv
rows=[]
for r in csv.DictReader(open('epoch_astrometry.csv')):
 def arr(k):return np.array(r[k].strip('()').split(', '),float)[use]
 use=np.array(r['used_by_agis_al'].strip('()').split(', '))=='true'
 if use.any():
  rows.append([(np.mean(arr('obs_time_tcb'))+float(r['obs_time_bary_corr']))/3.15576e16-7.5,np.deg2rad(np.mean(arr('scan_pos_angle'))),float(r['parallax_factor_al']),np.median(arr('centroid_pos_al')),np.mean(arr('colour_factor_al')),use.sum()])
t,h,p,y,c,n=np.array(rows).T
print(n.sum(),t.min(),t.max())
s,d=np.sin(h),np.cos(h)
X=np.c_[s,d,p,t*s,t*d,c]
for add in [[],[s*t*t/2,d*t*t/2],[np.sin(3*h),np.cos(3*h)],[np.sin(3*h),np.cos(3*h),s*t*t/2,d*t*t/2]]:
 print("extra terms",len(add),"acceleration",len(add)==4 or (len(add)==2 and np.allclose(add[0],s*t*t/2)))
 A=np.column_stack([X]+add)
 b=np.linalg.lstsq(A,y,rcond=None)[0]
 res=y-A@b
 print(b.round(3),np.std(res),np.std(res)*np.sqrt(np.diag(np.linalg.inv(A.T@A)))[-2:])
 u=t*365.25*2*np.pi/963
 B=np.column_stack([A,s*np.cos(u),s*np.sin(u),d*np.cos(u),d*np.sin(u)])
 z=np.linalg.lstsq(B,y,rcond=None)[0]
 print('963d circular, rms, semimajor axis',np.std(y-B@z),np.linalg.svd(z[-4:].reshape(2,2),compute_uv=False)[0])
 def profile(P):
  M=t[None,:]*365.25*2*np.pi/P+np.arange(180)[:,None]*np.pi/90
  E=M.copy()
  for it in range(12): E-=(E-.74*np.sin(E)-M)/(1-.74*np.cos(E))
  x=np.cos(E)-.74
  v=np.sqrt(1-.74**2)*np.sin(E)
  D=np.stack([s*x,s*v,d*x,d*v],axis=2)
  H=np.eye(len(t))-A@np.linalg.pinv(A)
  C=H@D
  coeff=np.linalg.pinv(C)@res
  rms=np.sqrt(np.mean((res-(C@coeff[:,:,None])[:,:,0])**2,axis=1))
  i=np.argmin(rms)
  return rms[i],np.linalg.svd(coeff[i].reshape(2,2),compute_uv=False)[0]
 print('eccentric free orientation, rms and alpha',profile(963))
 if len(add)==4:
  periods=np.arange(400,1601,5)
  rss=np.array([profile(P)[0] for P in periods])
  print('best period, rms, fraction equal or better than 963d',periods[rss.argmin()],rss.min(),np.mean(rss<=profile(963)[0]))
