from astro import *
from rv import data
from scipy.special import ndtr
period=np.unique(np.r_[np.geomspace(3,50,161),np.sqrt(np.array([3.,5,10])**3/.79)])
for red in [.22,.45,0]:
 tr,yr,Wr,Xr=data(red,red==.45)
 z=np.median(np.load('RV'+str(red)+'.npy'),axis=0)
 def model(z):return z[0]*orbit(tr,*z[1:])[2]
 Q=np.linalg.qr(Wr@np.column_stack([(model(z+dz)-model(z))/1e-5 for dz in np.eye(5)*1e-5]))[0]
 Wr-=Q@(Q.T@Wr)
 yr=Wr@(yr-model(z))
 W,r=setup()
 U=qmc.Sobol(3,seed=467).random_base2(13)
 ci=2*U[:,0]-1;si=np.sqrt(1-ci**2);O,f=2*np.pi*U[:,1:].T
 co,so,cf,sf=np.cos(O),np.sin(O),np.cos(f),np.sin(f)
 T=np.stack([so*cf+co*ci*sf,-so*sf+co*ci*cf,co*cf-so*ci*sf,-co*sf-so*ci*cf,si*cf,-si*sf],1)
 TT=(T[:,:,None]*T[:,None,:]).reshape(-1,36)
 out=[]
 for p in period:
  a=(.79*p*p)**(1/3)
  h=2*np.pi*tt/p; C=np.cos(h);S=np.sin(h);Z=0*C
  A0=np.stack([project(u[None,:],v[None,:])[0] for u,v in [(C,Z),(S,Z),(Z,C),(Z,S)]])@W.T*(a*165.621*.00095459/.79)
  v=2*np.pi*(tr-57936.875)/365.25/p
  R0=np.stack([np.cos(v),np.sin(v)])@Wr.T*(28.4329*.79**(-2/3)*p**(-1/3))
  G=np.zeros((6,6));G[:4,:4]=A0@A0.T;G[4:,4:]=R0@R0.T
  b=T@np.r_[A0@r,R0@yr];q=TT@G.ravel()
  sig=1/np.sqrt(q);u=b*sig
  wt=sig*np.exp(.5*u*u)
  def integ(m):return np.mean(wt*(ndtr(m/sig-u)-ndtr(-u)))
  total=integ(3)
  lo,hi=0,3
  for _ in range(16):
   mid=(lo+hi)/2
   if integ(mid)<.95*total:lo=mid
   else:hi=mid
  out.append([p,a,total*np.sqrt(2*np.pi)/3,hi,np.max(np.maximum(u,0)**2),1-integ(.3)/total])
 out=np.array(out)
 print(red,'global',np.trapezoid(out[:,2],np.log(period))/np.log(50/3),'peak',out[out[:,2].argmax()])
 print(out[np.abs(out[:,1,None]-[3,5,10]).argmin(0)])
 np.savetxt('outer'+str(red)+'.csv',out,delimiter=',',header='Pyr,aAU,BF_vs_no_outer,m95_MJ,max_dchi2,prob_gt_0.3MJ')
