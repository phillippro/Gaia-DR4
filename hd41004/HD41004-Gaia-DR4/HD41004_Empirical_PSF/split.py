from epsf import *
R=np.load('controls.npz');meta=R['meta'];sn=R['sn'];counts=R['counts']
a=np.genfromtxt('matched2D.csv',delimiter=',',skip_header=1)[:,1:]
I=[r['transit_id'] for r in csv.DictReader(open('matched2D.csv'))]
stars=np.unique(sn)
Y=[]
for k in range(5):
 tr=~np.isin(sn,stars[k::5])
 out=np.zeros_like(t)
 for m in [6,12]:
  sel=(used==1)&((j==1)==(m==6))
  trainmask=tr&((meta[:,2]==1)==(m==6))
  Z=counts[trainmask,:,:m];cx=meta[trainmask,0];cy=center(Z)
  ps=train(Z,cx,cy,m)
  W=np.array([z for z,ok in zip(windows,sel) if ok]);W/=W.sum((1,2))[:,None,None]
  dh=dy[sel]/w[sel];da=(-(104.382+3.575*t[sel])*np.cos(h[sel])+(-252.513+12.179*t[sel])*np.sin(h[sel]))/(176.8*(12/m))
  base=fit(W,v[sel],dh,da,ps,0)[0][:,0]
  b=fit(W,v[sel],dh,da,ps,.054)[0][:,0]
  out[sel]=u[sel]+w[sel]*(b-base)
 Y.append([np.median(out[(ids==i)&(used==1)]) for i in I])
solve(*a[:,:4].T,np.array(Y).T)
