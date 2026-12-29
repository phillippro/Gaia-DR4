from evidence import *
from scipy.linalg import solve_triangular
dates=tb.bjd.values-2457936.875
time=te[n:];time=time-time.mean()
def extrapolate(v):
 l,e,m,pl,i,o,w,K=v;P=np.exp(l);asin=K*P*np.sqrt(1-e*e)/(2*pi)
 def f(u):
  X,Y,d=xy(u,P,e,m)
  return K*((X*np.cos(w)-Y*np.sin(w))/d+e*np.cos(w)),X*np.sin(w)+Y*np.cos(w)
 return f(dates-asin*f(dates)[1]/C)[0]
G=approx_derivative(extrapolate,p)*1000
# Conditional uncertainty of the black hole orbit from the historical posterior.
Cphys=G@np.linalg.inv(np.c_[D,f.jac].T@np.c_[D,f.jac])[-8:,-8:]@G.T
delta=dates[:,None]-dates
def cov(err,gp=2):
 return Cphys+gp**2*np.exp(-.5*(delta/5)**2)+np.diag((err*(np.sin(np.radians(55))/np.sin(np.radians(tb.alt)))**.5)**2)
def choose():
 # Fisher information averaged over and across adjacent aliases.
 m=np.linspace(-width,width,5)
 fs=(cent[:,None]+np.array([[1],[1],[-1]])*m).T
 phase=2*pi*fs[:,None,:]*time[None,:,None]
 B=np.concatenate([np.sin(phase),np.cos(phase),np.ones((*phase.shape[:2],1))],axis=2)
 A=np.tile(np.eye(7)*20.,(5,1,1))
 obs=[];C=cov(4);nights=tb.night.values
 for k in range(120):
  if k:
   x=np.linalg.solve(C[np.ix_(obs,obs)],C[obs,:])
   E=B-x.T@B[:,obs,:]
   var=C.diagonal()-np.sum(x*C[obs,:],axis=0)
  else:E=B;var=C.diagonal()
  v=E/np.sqrt(np.maximum(var,1e-8))[None,:,None]
  b=v@A
  gain=1+np.sum(v*b,axis=2)
  score=np.log(gain).mean(0)
  ix=np.array([nights[j] for j in obs])
  for j in obs:
   score[abs(delta[j])<.09]=-1
  for night in set(ix):
   if np.sum(ix==night)>=2:score[nights==night]=-1
  best=np.argmax(score)
  if score[best]<0:break
  obs.append(best);A-=b[:,best,:,None]*b[:,best,None,:]/gain[:,best,None,None]
 return obs
if __name__=='__main__':
 a=choose();q=tb.iloc[a].copy();q.insert(0,'rank',range(1,len(q)+1));q.insert(1,'slot',a)
 q['Shanghai']=pd.to_datetime(q.utc)+pd.Timedelta(hours=8);q['airmass']=1/np.sin(np.deg2rad(q.alt))
 q.to_csv('rank.csv',index=False)
 print(len(a),np.sqrt(Cphys.diagonal()).min(),np.sqrt(Cphys.diagonal()).max());print(q.head(4))
