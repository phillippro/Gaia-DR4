from epsf import *
def original(Z,ax,m,q=0):
 x=np.arange(18)[None,:,None];y=np.arange(m)[None,None,:]
 dh=ac=0;ay=Z.sum(1).argmax(1)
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
 return b[:,0],model(b)
