import pixels as px
from pixels import *
if __name__=='__main__':
 px.zero=apply((ix*0.,ix*0.,0));base=u[ix]+px.zero[1]-px.zero[0]
 a=draws(168,365);a=a[a[:,8]==5.88]
 al,ac=orbit(a,a[:,5],a[:,6],a[:,7],t[ix],h[ix])
 with Pool(7) as pool:
  Y=[]
  for i,x in enumerate(pool.imap(apply,[(b,c,0) for b,c in zip(al,ac)])):
   Y.append(median(base+deltas(x,al[i]))-measured)
   if len(Y)%42==0:print(len(Y),flush=True)
 np.savez('extra.npz',a=a,Y=Y)
