from basevalidation import *
from model import I,orbit,draws,Q,y as measured
from multiprocessing import Pool
import sys,time
R=np.load('controls.npz');meta=R['meta'];sn=R['sn'];counts=R['counts']
test=np.isin(sn,np.unique(sn)[::5]);P=np.load('profiles.npz')
sel=used==1
ix=np.flatnonzero(sel);sub=[np.flatnonzero(ids[ix]==k) for k in I]
def median(A):return np.stack([np.median(A[...,k],axis=-1) for k in sub],-1)
L=[]
for m in [6,12]:
 l=np.flatnonzero((j[ix]==1)==(m==6));k=ix[l];ac=176.8*12/m
 Z=np.array([windows[ii] for ii in k]);Z/=Z.sum((1,2))[:,None,None]
 dh=dy[k]/w[k];da=(-(104.382+3.575*t[k])*np.cos(h[k])+(-252.513+12.179*t[k])*np.sin(h[k]))/ac
 ps=P[str(m)];tr=test&((meta[:,2]==1)==(m==6));V=counts[tr,:,:m]
 held=train(V,meta[tr,0],center(V),m)
 b=fit(Z,v[k],dh,da,ps,.05625)[0]
 L.append((l,k,m,Z,ps,held,b,dh,da,ac))
def apply(task):
 al,ac,which=task
 ans=np.zeros((3,len(ix)))
 for l,k,m,Z,ps,held,b,dh,da,scale in L:
  gen=[held,ps][which];xx,yy,sx,sy,amp,bg=b.T[:,:,None,None]
  def primary(a,c):
   dx=(np.arange(18)[None,:,None]-xx-a)/sx
   dy=(np.arange(m)[None,None,:]-yy-c)/sy
   return amp*map_coordinates(gen,np.broadcast_arrays(dx*6+72,dy*6+72),order=3,prefilter=False)
  z=Z+primary((al[l]/w[k])[:,None,None],(ac[l]/scale)[:,None,None])-primary(0,0)
  z/=z.sum((1,2))[:,None,None]
  single=fit(z,v[k],dh,da,ps,0)[0][:,0]
  double=fit(z,v[k],dh,da,ps,.05625)[0][:,0]
  anchor=original(z,v[k],m)[0]
  ans[:,l]=np.array([single,double,anchor])*w[k]
 return ans
def deltas(x,al):
 single,double,proxy=x-zero
 return np.stack([proxy+double-single,al+double-single,double,proxy])
if __name__=='__main__':
 start=time.time()
 zero=apply((ix*0.,ix*0.,0));base=u[ix]+zero[1]-zero[0]
 print('baseline diff',abs(median(base)-measured).max(),flush=True)
 assert abs(median(base)-measured).max()<1e-7
 with Pool(7) as pool:
  tasks=[(ix*0.+a,ix*0.+c,k) for k in [0,1] for a,c in [(.4,0),(-.4,0),(0,.4),(0,-.4)]]
  g=np.array([deltas(x,r[0]) for x,r in zip(pool.map(apply,tasks),tasks)])
  J=((g[::2]-g[1::2])/.8).reshape(2,2,4,-1)
  np.savez('response.npz',J=J,base=base,t=t[ix],h=h[ix],ids=ids[ix],j=j[ix],gate=gates[ix])
  print('jacobian',np.median(J[:,0],axis=2),time.time()-start,flush=True)
  a=draws(32,963)
  rng=np.random.default_rng(551);n=32
  a=np.vstack([a,np.c_[np.full(n,963),np.full(n,.74),np.full(n,np.deg2rad(97)),rng.uniform(-.5,.5,n),np.full(n,99),rng.uniform(-1,1,n),rng.uniform(0,2*np.pi,n),np.repeat([.15,.2,.35,.5],8),np.zeros(n)]])
  al,ac=orbit(a,a[:,5],a[:,6],a[:,7],t[ix],h[ix])
  Y=[]
  for i,x in enumerate(pool.imap(apply,[(b,c,0) for b,c in zip(al,ac)])):
   Y.append(median(base+deltas(x,al[i]))-measured)
   if len(Y)%32==0:
    np.savez('direct.npz',a=a[:len(Y)],Y=Y)
    print(len(Y),time.time()-start,flush=True)
