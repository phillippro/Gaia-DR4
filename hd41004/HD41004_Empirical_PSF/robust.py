from epsf import *
a=np.genfromtxt('matched2D.csv',delimiter=',',skip_header=1)[:,1:]
I=[r['transit_id'] for r in csv.DictReader(open('matched2D.csv'))]
R=np.load('controls.npz');meta=R['meta'];sn=R['sn'];counts=R['counts']
trainset=~np.isin(sn,np.unique(sn)[::5])
target=np.c_[v,[next(int(r['ccd_row']) for r in im if r['transit_id']==k) for k in ids],j,gates,[(int(k)>>15)&3 for k in ids],t,w]
Q=[.035,.045,.054,.065,.075]
out=np.zeros((len(t),len(Q)+2))
for m in [6,12]:
 for fov in [-1,0,1]:
  sel=(used==1)&((j==1)==(m==6))
  trainmask=trainset&((meta[:,2]==1)==(m==6))
  if fov>=0:
   sel&=target[:,4]==fov;trainmask&=meta[:,4]==fov
  if not sel.any():continue
  Z=counts[trainmask,:,:m];cx=meta[trainmask,0];cy=center(Z)
  ps=train(Z,cx,cy,m)
  W=np.array([z for z,k in zip(windows,sel) if k]);W/=W.sum((1,2))[:,None,None]
  dh=dy[sel]/w[sel];da=(-(104.382+3.575*t[sel])*np.cos(h[sel])+(-252.513+12.179*t[sel])*np.sin(h[sel]))/(176.8*(12/m))
  base=fit(W,v[sel],dh,da,ps,0)[0][:,0]
  for k,q in (enumerate(Q) if fov<0 else [(5,.054)]):
   b=fit(W,v[sel],dh,da,ps,q)[0][:,0]
   out[sel,k]=u[sel]+w[sel]*(b-base)
  if fov==-1:
   b=fit(W,v[sel],-dh,-da,ps,.054)[0][:,0]
   out[sel,6]=u[sel]+w[sel]*(b-base)
Y=np.array([np.median(out[(ids==i)&(used==1)],axis=0) for i in I])
np.savetxt('variants.csv',Y,delimiter=',',header='q035,q045,q054,q065,q075,byFOV,reverse',comments='')
solve(*a[:,:4].T,Y)
