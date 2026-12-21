import numpy as np,csv
from scipy.stats import f
D=[]
for r in csv.DictReader(open('EPOCH_ASTROMETRY')):
 m=np.array(r['used_by_agis_al'][1:-1].split(', '))=='true'
 if not m.any():continue
 def get(k):return np.array(r[k][1:-1].split(','),float)[m]
 a,y,e,t=map(get,['scan_pos_angle','centroid_pos_al','centroid_pos_error_al','obs_time_tcb'])
 D.append([*np.average([a,y,t],axis=1,weights=e**-2),float(r['parallax_factor_al']),len(a),float(r['obs_time_bary_corr'])])
a,y,t,p,n,c=np.array(D).T;t=(t+c)/8.64e13
s=np.sin(np.deg2rad(a));b=np.cos(np.deg2rad(a));u=t/365.25-7
X=np.array([s,b,u*s,u*b,p]).T
fit=lambda x,y:np.linalg.lstsq(x,y,rcond=None)[0]
print(len(y),n.sum(),np.ptp(t),fit(X,y))
y=(y-X@fit(X,y))*1000
print(np.std(y),max(abs(y)),np.round(np.sort(y)[[0,1,-2,-1]],2))
Y=np.array(D)[:,1]*1000
t=t+2455197.5-2458700-1.55e-8*(2455197.5+t-2443144.5)
hip=np.array([(274.96183951-274.96183612397056)*np.cos(np.deg2rad(-1.93861)),(-1.93861153+1.9386127546452496)])*3.6e9
X=np.vstack((X,[1,0,-25.75,0,0],[0,1,0,-25.75,0]))
Y=np.r_[Y,hip]
sig=np.r_[np.full(len(t),32.2),np.hypot(1480,1000),np.hypot(1020,1000)]
s=np.r_[s,1,0];b=np.r_[b,0,1];t=np.r_[t,[2448349.0625-2458700]*2]
Q=np.linalg.qr(X/sig[:,None])[0]
v=Y/sig;v-=Q@(Q.T@v)
print('hip normalized',v[-2:])
np.savetxt('ast.txt',np.c_[t,s,b,sig,v,Q])
