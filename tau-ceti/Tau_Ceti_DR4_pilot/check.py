import pandas as pd,numpy as np
a=pd.read_csv('astro.csv')
def ar(x):return np.array([[float({'true':1,'false':0,'null':np.nan}.get(k.strip(),k)) for k in v.strip('()[]').split(',')] for v in x])[:,1:]
t=ar(a.obs_time_tcb)/3.15576e16-7.5
s=np.radians(ar(a.scan_pos_angle))
p=a.parallax_factor_al.values[:,None]
w=ar(a.centroid_pos_al)
u=ar(a.used_by_agis_al)==1
f=ar(a.ccd_proc_flags).astype(int)
g=ar(a.gates)
X=np.stack([np.sin(s),np.cos(s),np.sin(s)*t,np.cos(s)*t,p+0*t],axis=-1)
from glob import glob
def solve(X,y):return np.linalg.lstsq(X,y,rcond=None)[0]
def residual(X,y):return y-X@solve(X,y)
def med(x,mask):return np.nanmedian(np.where(mask,x,np.nan),axis=1)
def pack(a,target=False):
 t=ar(a.obs_time_tcb)/3.15576e16-7.5
 s=np.radians(ar(a.scan_pos_angle))
 p=a.parallax_factor_al.values[:,None]
 w=ar(a.centroid_pos_al)
 u=(ar(a.used_by_agis_al)==1)&np.isfinite(w+s+t+p)
 j=u.sum(1)>=5
 a=a[j].copy();t,s,p,w,u=[v[j] for v in (t,s,p,w,u)]
 x=np.stack([np.sin(s),np.cos(s),np.sin(s)*t,np.cos(s)*t,p+0*t],axis=-1)
 if target:w=w-0.5*t**2*(-.01687*np.sin(s)+.00837*np.cos(s))
 b=solve(x[u],w[u]);r=w-x@b
 a['time']=med(t,u);a['angle']=med(s,u);a['r']=med(r,u);a['fov']=(a.transit_id.values>>15)&3
 return a.sort_values('time'),b
d,b=pack(a,True)
print('5p',b,'N',len(d),'saturated',((f[u]&256)>0).sum(),'gate',np.unique(g[u]))
def photo(file):return pd.read_csv('EPOCH_PHOTOMETRY'+file+'.csv').set_index('transit_id').reindex(d.transit_id)
ph=photo('');cc=photo('_CCD')
print('G match',ph.g_mag.count(),'ccd match',cc.af_flux.count())
refs=[]
for file in sorted(glob('refs/*.csv')):
 z,_=pack(pd.read_csv(file))
 dt=np.abs(d.time.values[:,None]-z.time.values)*31557600
 v=np.where((dt<20)&(d.fov.values[:,None]==z.fov.values),z.r.values,np.nan)
 print(file,np.isfinite(v).sum())
 refs.append(np.nanmean(v,axis=1))
if refs:
 d['nr']=np.isfinite(refs).sum(0);d['ref']=np.nanmedian(refs,axis=0)
d['G']=ph.g_mag.values
d['color']=(ph.bp_mag-ph.rp_mag).values
d['AF']=cc.af_mag.map(lambda x:np.nanmedian(np.fromstring(x[1:-1],sep=',')) if isinstance(x,str) else np.nan).values
d[['transit_id','time','r','G','AF','color','angle','parallax_factor_al','fov','ac_rate','zeta']+(['ref','nr'] if refs else [])].to_csv('transits.csv',index=False)
def test(d,cols):
 D=d.dropna(subset=cols)
 T=D.time.values; S=D.angle.values;Y=D.r.values
 X=np.c_[np.sin(S),np.cos(S),T*np.sin(S),T*np.cos(S),D.parallax_factor_al]
 Z=D[cols].values;Z=Z-Z.mean(0)
 def cv(x):
  h=np.abs(T[:,None]-T)>7/365.25
  err=np.array([Y[i]-x[i]@solve(x[m],Y[m]) for i,m in enumerate(h)])
  return np.round([np.sqrt(np.mean(err**2)),np.median(abs(err))],4)
 A=np.c_[X,Z]
 print(cols,len(D),cv(X),cv(A), 'coef',solve(A,Y)[5:])
 if not cols:
  def orbit(P):
   q=2*np.pi*T*365.25/P
   M=np.c_[X,X[:,:2]*np.cos(q[:,None]),X[:,:2]*np.sin(q[:,None])]
   B=solve(M,Y); return [P,1-np.sum((Y-M@B)**2)/np.sum(residual(X,Y)**2),np.linalg.norm(B[5:].reshape(2,2),2),B[4]+b[4]]
  print(orbit(385.2),max(map(orbit,range(310,411)),key=lambda x:x[1]))
for c in [[],['G'],['AF'],['color'],['ac_rate'],['zeta'],['fov']]+([['ref']] if refs else []):test(d,c)
# Within-transit comparison with AF-specific offsets
mag=np.array([np.fromstring(v[1:-1],sep=',') for v in cc.af_mag])
R=(w-X@b)[d.index]
mask=u[d.index]&np.isfinite(mag+R)
def center(y,m):
 return y-np.nanmean(np.where(m,y,np.nan),axis=1)[:,None]
I=np.broadcast_to(np.eye(9),(len(d),9,9))
F=np.stack([center(i,mask) for i in I.transpose(2,0,1)]+[center(mag,mask)],axis=-1)
Y=center(R,mask)
print('paired',mask.sum())
for k in [9,10]:
 errors=[]
 for i in range(len(d)):
  m=mask&(abs(d.time.values-d.time.iloc[i])[:,None]>7/365.25)
  fit=solve(F[m,:k],Y[m]);errors.extend((Y[i]-F[i,:,:k]@fit)[mask[i]])
 print('within',k,np.sqrt(np.mean(np.square(errors))),np.median(abs(np.array(errors))),solve(F[mask,:k],Y[mask])[-1])
for k in [2,3]:
 d['sin']=np.sin(k*d.angle);d['cos']=np.cos(k*d.angle)
 test(d,['sin','cos'])
if refs:
 print('coverage',d.nr.value_counts())
 test(d[d.nr>=2],['ref'])
T=d.time.values;S=d.angle.values
H=np.c_[np.sin(S),np.cos(S),T*np.sin(S),T*np.cos(S),d.parallax_factor_al]
def out(x,y):
 return np.array([y[i]-x[i]@solve(x[m],y[m]) for i,m in enumerate(abs(T[:,None]-T)>7/365.25)])
W=np.where(u[d.index],ar(d.centroid_pos_error_al)**-2,0)
A=np.nansum(W*R,1)/W.sum(1)
for y in [d.r.values,A]:
 for z in [H,np.c_[H,d.G-d.G.mean()],np.c_[H,d.ref-d.ref.mean()]]:
  print('cv',np.mean(out(z,y)**2)**.5,np.median(abs(out(z,y))))
for P in [160,365.25,385.2,642]:
 q=2*np.pi*T*365.25/P
 V=np.c_[H[:,:2]*np.cos(q[:,None]),H[:,:2]*np.sin(q[:,None])]
 M=np.c_[H,V]
 B=solve(M,d.r)
 print('orbit P, parallax, amplitude, CV, maximum multiple correlation of parallax with orbital terms after removing linear motion',P,b[4]+B[4],np.linalg.norm(B[5:].reshape(2,2),2),np.mean(out(M,d.r.values)**2)**.5,np.sqrt(1-np.linalg.norm(residual(np.c_[H[:,:4],V],H[:,4]))**2/np.linalg.norm(residual(H[:,:4],H[:,4]))**2))
d['weighted']=A
d['cv_base']=out(H,d.r.values);d['cv_G']=out(np.c_[H,d.G-d.G.mean()],d.r.values);d['cv_neighbors']=out(np.c_[H,d.ref-d.ref.mean()],d.r.values)
d[['transit_id','time','r','weighted','G','AF','color','angle','parallax_factor_al','fov','ac_rate','zeta','ref','nr','cv_base','cv_G','cv_neighbors']].to_csv('transits.csv',index=False)
for y in [d.r.values,A]:
 for z in [np.c_[H,np.ones(len(d))],np.c_[H,np.ones(len(d)),d.G]]:
  print('intercept or intercept+G',np.mean(out(z,y)**2)**.5)
 print('direct subtraction',np.mean(out(H,y-d.ref.values)**2)**.5)
for y in [d.r.values,A]:
 for P in [385.2,365.25]:
  q=2*np.pi*T*365.25/P
  V=np.c_[H[:,:2]*np.cos(q[:,None]),H[:,:2]*np.sin(q[:,None])]
  for Z in [H,np.c_[H,np.ones(len(d))]]:
   M=np.c_[Z,V];B=solve(M,y)
   print('offset test',P,len(B),np.linalg.norm(B[-4:].reshape(2,2),2),b[4]+B[4],np.mean(out(M,y)**2)**.5)
