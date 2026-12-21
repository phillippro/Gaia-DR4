from corr import *
def xcor(x,y,center=0,dr=4,sm=0):
 z=np.arange(int(round(center))-dr-1,int(round(center))+dr+2)
 x=gf(x,sm) if sm else x
 y=gf(y,sm) if sm else y
 a=correlate(x,y,'same')[len(x)//2+z]/np.linalg.norm(x)/np.linalg.norm(y)
 i=1+np.argmax(a[1:-1])
 if a[i-1]>a[i] or a[i+1]>a[i]:return np.nan,0
 return z[i]+.5*(a[i-1]-a[i+1])/(a[i-1]+a[i+1]-2*a[i]),a[i]
def calibration(arm):
 c=np.load('comb%d.npy'%arm);c-=gf(c,7,axis=2)
 rows=[]
 for k in range(1,c.shape[1]-1):
  for i in range(300,4000,300):
   if i==2100:continue
   a=c[:,k,i-135:i+135]
   x=[]
   for j,z in zip([0,1,4,5],[-1.8,-1.8,1.13,1.13] if arm==1 else [-6.6,-6.6,.31,.31]):
    u,r=xcor(a[j],a[2]+a[3],z,2)
    x.append(u if r>.55 else np.nan)
   rows.append([k,i,*x])
 return np.array(rows)
if __name__=='__main__':
 for arm in [1,3]:
  x=calibration(arm);np.save('cal%d'%arm,x)
  print(arm,'good',np.isfinite(x).sum(0))
  for k in [5,12,19,24,30]:
   print(k,x[x[:,0]==k,2:].T.round(2))
