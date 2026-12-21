from astropy.table import Table
import numpy as np
d=Table.read('epoch.vot',format='votable')
mask=np.vstack([v if len(v) else np.zeros(10) for v in d["used_by_agis_al"]]).astype(bool)
def col(k):
 z=np.vstack([v if len(v) else np.zeros(10) for v in d[k]]).astype(float) if d[k].dtype.kind=="O" else np.asarray(d[k],float)
 return np.asarray(z if z.ndim==2 else z[:,None]+np.zeros(mask.shape))[mask]
t=(col('obs_time_tcb')+col('obs_time_bary_corr'))/86400e9
x=t/365.25-7.5
u=np.deg2rad(col('scan_pos_angle'))
s,c=np.sin(u),np.cos(u)
A=np.array([s,c,x*s,x*c,col('parallax_factor_al'),col('colour_factor_al'),s*x*x/2,c*x*x/2,s*x**3/6,c*x**3/6]).T
y=col('centroid_pos_al')-A[:,:5]@[0,0,3034.809157,727.091511,165.62127]
err=col('centroid_pos_error_al')
g=np.where(mask)[0]
print(len(g),len(set(g)),np.percentile(y,[0,5,50,95,100]))
print(len(d),np.percentile(err,[0,50,100]),x.min(),x.max())
print(np.linalg.lstsq(A,y,rcond=None)[0],np.std(y-A@np.linalg.lstsq(A,y,rcond=None)[0]))
D=[]
for j in np.unique(g):
 h=g==j
 w=1/err[h]**2
 D.append([np.average(y[h],weights=w),w.sum()**-.5,x[h].mean(),*np.average(A[h,:6],weights=w,axis=0)])
D=np.array(D)
print(D[np.argsort(abs(D[:,0]))[-9:],:3])
ra,dec=np.deg2rad([50.00207444599877,-43.0662495277265])
def tri(a,b):
 return np.array([[-np.sin(a),np.cos(a),0],[-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)],[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]])
R=tri(ra,dec)@tri(*np.deg2rad([49.97176989,-43.07154908])).T
pm=np.array([3034.809157,727.091511])
k=87.758*1.022712e-6*.165621
dt=-26.25
pos=R[:2,2]/R[2,2]*206264806.25-pm*dt/(1+k*dt)
vel=R[:2,:2]@[3038.34,726.58]-pm/(1+k*dt)**2
print('hip residuals',pos,vel)
