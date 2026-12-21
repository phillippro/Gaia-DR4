from orbit import *
from scipy.ndimage import map_coordinates,gaussian_filter,spline_filter
def center(Z):
 # AC core location via local log parabola
 s=Z.sum(1);k=np.clip(s.argmax(1),1,s.shape[1]-2)
 L,C,R=np.log(np.maximum(.00001,s[np.arange(len(Z))[:,None],k[:,None]+np.arange(-1,2)])).T
 return k+np.clip(.5*(R-L)/np.maximum(.1,2*C-L-R),-.7,.7)
def train(Z,cx,cy,m,overs=6):
 # normalized local regression on subpixel grid
 n=overs;lim=12*n;sz=2*lim+1
 ax=np.broadcast_to((np.arange(18)[None,:,None]-cx[:,None,None]),Z.shape)
 ay=np.broadcast_to((np.arange(m)[None,None,:]-cy[:,None,None]),Z.shape)
 ii=np.rint(ax*n).astype(int)+lim;jj=np.rint(ay*n).astype(int)+lim
 ind=(np.clip(ii,0,sz-1)*sz+np.clip(jj,0,sz-1)).ravel()
 def smooth(a):return gaussian_filter(np.bincount(ind,weights=a.ravel(),minlength=sz**2).reshape(sz,sz),.85)
 den=smooth(np.ones_like(Z));num=smooth(Z)
 return spline_filter(num/np.maximum(den,.01))
def fit(Z,guess,dh,ac,ps,q,full=True):
 m=Z.shape[2];x=np.arange(18)[None,:,None];y=np.arange(m)[None,None,:]
 def ev(dx,dy):
  a,b=np.broadcast_arrays(dx,dy)
  return map_coordinates(ps,[a*6+72,b*6+72],order=3,prefilter=False)
 def func(b):
  xx,yy,sx,sy,flux,bg=b.T[:,:,None,None]
  z=ev((x-xx)/sx,(y-yy)/sy)
  if q:z+=q*ev((x-xx-dh[:,None,None])/sx,(y-yy-ac[:,None,None])/sy)
  return flux*z+bg
 ax=guess;ay=center(Z);z=ax*0
 b=np.c_[ax,ay,z+1,z+1,z+1,z]
 for it in range(6):
  pred=func(b);W=np.maximum(pred,.001)**-.5
  J=np.stack([((func(b+e*.001)-pred)*1000*W).reshape(len(Z),-1) for e in np.eye(6)],axis=2)
  res=((Z-pred)*W).reshape(len(Z),-1,1)
  db=(np.linalg.pinv(J)@res)[:,:,0]
  b=np.clip(b+db,np.c_[ax-.9,ay-.9,z+.75,z+.7,z+.6,z-.001],np.c_[ax+.9,ay+.9,z+1.3,z+1.4,z+1.4,z+.001])
 return b,func(b)
