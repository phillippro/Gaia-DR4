from spec import *
def proc(y):
 a=y-gf(y,16)
 scale=np.median(np.abs(a),axis=1)[:,None]*6
 return np.clip(a,-scale,scale)
def cc(x,y,v=60):
 c=correlate(x,y,'same')/np.linalg.norm(x)/np.linalg.norm(y);n=len(c)//2
 i=np.argmax(c[n-v:n+v])+n-v
 return i-n+.5*(c[i-1]-c[i+1])/(c[i-1]+c[i+1]-2*c[i]),c[i]
if __name__=='__main__':
 for arm in [3,1]:
  a=np.load('arm%d.npy'%arm)
  t,j,h=[proc(z) for z in [a[0],a[1],a[[2,7,9,10,11,12]].sum(axis=0)]]
  wave=l1(arm,'WAVE')[-len(t):]
  for k in range(1,len(t)-1):
   sl=slice(150,3900)
   if k%2==0 or arm==3:print(arm,k,int(wave[k,2000]),np.round([*cc(t[k,sl],j[k,sl]),*cc(h[k,sl],j[k,sl]),*cc(h[k,sl],t[k,sl])],2))
