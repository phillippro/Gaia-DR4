from orbit import *
from scipy.special import ndtr
def fit2(m,q=.054,sign=1):
 sel=(used==1)&((j==1)==(m==6))
 Z=np.array([z for z,ok in zip(windows,sel) if ok]);Z/=Z.sum((1,2))[:,None,None]
 x=np.arange(18)[None,:,None];y=np.arange(m)[None,None,:]
 dh=dy[sel,None,None]/w[sel,None,None]
 ac=sign*(-(104.382+3.575*t[sel])*np.cos(h[sel])+(-252.513+12.179*t[sel])*np.sin(h[sel]))[:,None,None]/(176.8*(12/m))
 ax=v[sel];ay=Z.sum(1).argmax(1)
 def model(b):
  xx,yy,sx,sy,flux,bg=b.T[:,:,None,None]
  def ps(dx,da):
   return (.68*prof(dx,sx)+.21*prof(dx,1.48)+.11*prof(dx,4))*(.85*prof(da,sy)+.15*prof(da,1.8*m/12))
  return flux*(ps(x-xx,y-yy)+q*ps(x-xx-dh,y-yy-ac))+bg
 b=np.c_[ax,ay,ax*0+.67,ax*0+.76*m/12,ax*0+1,ax*0]
 for it in range(9):
  pred=model(b);W=1/np.maximum(pred,.001)**.5
  J=np.stack([((model(b+e*.0001)-pred)*10000*W).reshape(len(Z),-1) for e in np.eye(6)],axis=2)
  res=((Z-pred)*W).reshape(len(Z),-1,1)
  db=(np.linalg.pinv(J)@res)[:,:,0]
  b=np.clip(b+db,np.c_[ax-.9,ay-1,ax*0+.45,ax*0+.30*m/12,ax*0+.6,ax*0-.001],np.c_[ax+.9,ay+1,ax*0+1,ax*0+1.4*m/12,ax*0+1.4,ax*0+.001])
 return sel,x0[sel]+w[sel]*b[:,0],Z,model(b)
