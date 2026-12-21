from epsf import *
a=np.genfromtxt('matched2D.csv',delimiter=',',skip_header=1)[:,1:]
I=[r['transit_id'] for r in csv.DictReader(open('matched2D.csv'))]
P=np.load('profiles.npz')
sel=(~np.isin(ids,I))&(j>1)&(abs(dy)>180)
def coords(sel,m):
 W=np.array([z for z,k in zip(windows,sel) if k]);W/=W.sum((1,2))[:,None,None]
 dh=dy[sel]/w[sel];da=(-(104.382+3.575*t[sel])*np.cos(h[sel])+(-252.513+12.179*t[sel])*np.sin(h[sel]))/(176.8*(12/m))
 return W,dh,da
W,dh,da=coords(sel,12)
qs=np.arange(.015,.131,.005);scores=[]
for q in qs:
 b,M=fit(W,v[sel],dh,da,P['12'],q)
 scores.append(np.sum((W-M)**2/np.maximum(M,.001),axis=(1,2)))
scores=np.array(scores)
groups=np.unique(ids[sel]);Q=np.array([np.median(qs[np.argmin(scores[:,ids[sel]==i],axis=0)]) for i in groups])
print('ratio windows, transits, percentiles',sel.sum(),len(Q),np.percentile(Q,[0,16,50,84,100]),flush=True)
np.savetxt('ratio.csv',np.column_stack([groups,Q.astype(str)]),delimiter=',',fmt='%s',header='transit_id,flux_ratio',comments='')
out=np.zeros_like(t)
for m in [6,12]:
 sel=(used==1)&((j==1)==(m==6))
 W,dh,da=coords(sel,m)
 b0=fit(W,v[sel],dh,da,P[str(m)],0)[0][:,0]
 b1=fit(W,v[sel],dh,da,P[str(m)],np.median(Q))[0][:,0]
 out[sel]=u[sel]+w[sel]*(b1-b0)
Y=np.array([np.median(out[(ids==i)&(used==1)]) for i in I])[:,None]
np.savetxt('image_q_centroids.csv',Y)
ps,_,_=solve(*a[:,:4].T,Y)
np.savetxt('image_q_periods.csv',np.c_[grid,ps],delimiter=',',header='days,rms_mas',comments='')
solve(*a[:,:4].T,Y,False)
