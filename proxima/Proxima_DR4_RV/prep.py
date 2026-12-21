import pandas as pd,numpy as np,glob
d=pd.read_csv('csv.data')
cols='obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al used_by_agis_al colour_factor_al'.split()
for k in cols:d[k]=d[k].str.strip('()').str.split(', ')
a=d.explode(cols);a=a[a.used_by_agis_al=='true'].copy()
for k in cols:
 if k!='used_by_agis_al':a[k]=pd.to_numeric(a[k])
t=(a.obs_time_tcb*1e-9+a.obs_time_bary_corr*1e-9)/86400+2455197.5-2457936.875
u=t/365.25
s=np.sin(np.deg2rad(a.scan_pos_angle));c=np.cos(np.deg2rad(a.scan_pos_angle))
D=1+768.024*(-21.942726/4.74047*u-a.obs_time_bary_corr*1e-9/499.00478)/206264806
X=np.array([s,c,a.parallax_factor_al,s*u,c*u,a.colour_factor_al]).T
y=(a.centroid_pos_al*D).values
er=a.centroid_pos_error_al.values
b=np.linalg.lstsq(X/er[:,None],y/er,rcond=None)[0]
a['res']=y-X@b
print(len(a),b,a.res.describe(),er.mean())
z=pd.DataFrame(np.c_[t,X,a.res,er],index=a.index)
g=z.groupby(level=0).mean();g[8]=np.sqrt(z[8].pow(2).groupby(level=0).sum())/z.groupby(level=0).size()
print(g.describe().T.iloc[-2:],g[7].abs().nlargest())
np.savetxt('al.txt',g)
r=[]
for i,f in enumerate(sorted(glob.glob('data*/rad*/*'))):
 v=np.loadtxt(f);v[:,0]+=2400000*(i>0)-2457936.875
 print(f,v.shape,v[:,1].std(),v[:,2].mean())
 r.extend(np.c_[v,np.full(len(v),i)])
np.savetxt('rv.txt',r)
