from astropy.table import Table
import numpy as np
d=Table.read('epoch.xml',format='votable')
mask=np.vstack([v if len(v) else np.zeros(10) for v in d["used_by_agis_al"]]).astype(bool)
def col(k):
 z=np.vstack([v if len(v) else np.zeros(10) for v in d[k]]).astype(float) if d[k].dtype.kind=="O" else np.asarray(d[k],float)
 return np.asarray(z if z.ndim==2 else z[:,None]+np.zeros(mask.shape))[mask]
t=(col('obs_time_tcb')+col('obs_time_bary_corr'))/86400e9
x=t/365.25-7.5
u=np.deg2rad(col('scan_pos_angle'))
s,c=np.sin(u),np.cos(u)
A=np.array([s,c,x*s,x*c,col('parallax_factor_al'),col('colour_factor_al'),s*x*x/2,c*x*x/2,s*x**3/6,c*x**3/6]).T
y=col('centroid_pos_al')-A[:,:5]@[0,0,49.446,-114.16,23.82]
err=col('centroid_pos_error_al')
g=np.where(mask)[0]
print(len(g),len(set(g)),np.percentile(y,[0,5,50,95,100]))
E=m=2*np.pi*(t+2455197.5-2451145.39)/526.5239
e=.8999
for _ in range(30):E=E-(E-e*np.sin(E)-m)/(1-e*np.cos(E))
z=(np.cos(E)-e+1j*np.sin(E)*np.sqrt(1-e*e))*np.exp(-1j*np.deg2rad(48.45))*.04488
B=np.array([z.real*c,z.real*s,z.imag*s,-z.imag*c]).T
D=[]
for j in sorted(set(g)):
 h=g==j
 w=1/err[h]**2
 D.append([np.average(y[h],weights=w),w.sum()**-.5,x[h].mean(),*np.average(np.c_[A,B][h],weights=w,axis=0)])
D=np.array(D)
print(D[np.argsort(abs(D[:,0]))[-5:],:3])
for noise in [.03,.06,.10]:
 for n in [8,10]:
  h=abs(D[:,0])<1
  W=1/np.hypot(noise,D[h,1])
  X=D[h,3:3+n]*W[:,None]; Y=D[h,0]*W; Z=D[h,-4:]*W[:,None]
  fit=np.linalg.pinv(X)
  r=Y-X@fit@Y
  print(noise,n,h.sum(),np.round((fit@Y)[6:],4),np.round(np.linalg.norm(fit,axis=1)[6:],4),r@r, np.std(r/W))
  i,o=np.deg2rad(np.meshgrid(np.arange(2,180,.5),np.arange(0,360,2)))
  f=np.array([np.cos(o),np.sin(o),np.cos(o)*np.cos(i),np.sin(o)*np.cos(i)])/np.sin(i)
  Z=Z-X@fit@Z
  chi=(np.sum(f*((Z.T@Z)@f.reshape(4,-1)).reshape(f.shape),axis=0)-2*np.einsum('i,ijk->jk',r@Z,f)).min(axis=0)
  print(np.argmin(chi)*.5+2,chi.min(),[(a,round(float(chi[int(2*a-4)]-chi.min()),1)) for a in [6.5,10,15,20,30,45,90,150,165,173.5]])
  if n==10:
   np.savetxt("profile_%03d.csv"%round(noise*1000),np.c_[np.arange(2,180,.5),chi-chi.min()],delimiter=",",header="i_deg,delta_chi2")
   C=f.reshape(4,-1)
   idx=(np.sum(C*((Z.T@Z)@C),axis=0)-2*r@Z@C).argmin()
   print('node',np.rad2deg(o.flat[idx]),'range', np.where(chi-chi.min()<3.84)[0][[0,-1]]*.5+2,'acc', (fit@(Y-(D[h,-4:]*W[:,None])@C[:,idx]))[6:])
   if noise==.03:
    Q=np.linalg.qr(Z)[0]
    R=np.random.default_rng(41).choice([-1,1],(50000,len(r)))*r
    print('wild',np.mean(((R@Q)**2).sum(axis=1)>=-chi.min()),'free',np.sum((Q.T@r)**2))
    print('min time',min(abs((t+2455197.5-2451145.39+263.26195)%526.5239-263.26195)))
for j in [-1,0,1,2,3,4,5]:
 h=np.floor(D[:,2]+3.5)!=j
 W=1/np.hypot(.03,D[h,1])
 X=D[h,3:13]*W[:,None]; Y=D[h,0]*W; Z=D[h,-4:]*W[:,None]
 fit=np.linalg.pinv(X);r=Y-X@fit@Y
 i,o=np.deg2rad(np.meshgrid(np.arange(4,178,.5),np.arange(0,360,2)))
 C=(np.array([np.cos(o),np.sin(o),np.cos(o)*np.cos(i),np.sin(o)*np.cos(i)])/np.sin(i)).reshape(4,-1)
 U=Z-X@fit@Z
 chi=np.sum(C*((U.T@U)@C),axis=0)-2*r@U@C
 idx=chi.argmin()
 print(j,h.sum(),np.rad2deg(i.flat[idx]),np.rad2deg(o.flat[idx]),chi.min(),chi.reshape(i.shape)[:,5].min()-chi.min())
import numpy as np
t,y,s=np.loadtxt('HD4113_PFS.vels',skiprows=1,usecols=(0,1,2)).T
def kep(t):
 m=(t-2451145.390)*2*np.pi/526.5239
 e=.8999
 E=m.copy()
 for _ in range(25):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
 w=np.deg2rad(-48.45)
 f=np.arctan2(np.sqrt(1-e**2)*np.sin(E),np.cos(E)-e)
 return 89.16*(np.cos(w+f)+e*np.cos(w))
x=(t-2451545)/365.25-17.5
v=y-kep(t)
for split in [0,1]:
 a=np.array([x**j for j in range(4)]+[1.*(x>.5)]*split).T
 b=np.linalg.lstsq(a,v,rcond=None)[0]
 print(b,np.sqrt(np.diag(np.linalg.inv(a.T@a)))*np.std(v-a@b,ddof=a.shape[1]))
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(8,4))
for k,color in zip([30,60,100],['#134674','#088779','#af562d']):
 i,chi=np.loadtxt('profile_%03d.csv'%k,delimiter=',').T
 ax.plot(i,chi,label=f'{k} μas',color=color,lw=2)
ax.axvline(6.5,color='grey',ls=':')
ax.axhline(3.84,color='grey',ls='--',lw=.8)
ax.set(xlim=(0,180),ylim=(0,24),xlabel='Inclination of HD 4113 b (deg)',ylabel='Profile Δχ²',title='HD 4113 b   /   Gaia DR4 with fixed RV phase and free jerk')
ax.legend(title='Transit noise floor',frameon=False)
fig.tight_layout()
fig.savefig('profiles.png',dpi=180)
